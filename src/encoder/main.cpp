#include "dsp/compiler.hpp"
#include "ext/tns.hpp"
#include "ext/inf.hpp"
#include "ext/ps.hpp"
#include "decoder/decoder_core.hpp"
#include "container/cover.hpp"
#include "container/lx_track.hpp"
#include "lxvoxel/version.h"

#include <array>
#include <bit>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <thread>
#include <vector>
#include <fstream>
#include <filesystem>
#include <optional>
#include <iterator>
#include <sstream>
#if defined(LXVOXEL_NEON) || defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#endif
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#include <immintrin.h>
#endif
// Spin-wait hint of the worker threads (the x86 PAUSE; YIELD on AArch64).
static inline void lx_cpu_relax() noexcept {
#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
    _mm_pause();
#elif (defined(__aarch64__) || defined(_M_ARM64)) && (defined(__GNUC__) || defined(__clang__))
    __asm__ __volatile__("yield");
#else
    std::this_thread::yield();
#endif
}

#if defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <shlobj.h>
#include <fcntl.h>
#include <io.h>
#endif

#if defined(__linux__)
#include <pthread.h>
#include <sched.h>
#endif


#include "bitstream/format.hpp"
#include "rANS/rans.hpp"
#include "io/fast_io.hpp"
#include "io/audio_input.hpp"
#include "metadata/metadata.hpp"
#include "FEAR/fear.hpp"
#include "quant/tile.hpp"
#include <mutex>
#include <condition_variable>
#include <streambuf>
#include <exception>
// v0.55: in-memory pipe from the encoder's Writer (producer thread) to the in-process INF analysis decoder (consumer).
struct LxPipeBuf : std::streambuf {
    std::mutex m; std::condition_variable cv; std::vector<char> data; size_t rd=0; bool eof=false; std::vector<char> chunk;
    void put(const uint8_t* p,size_t n,bool last){ { std::lock_guard<std::mutex> g(m); data.insert(data.end(),reinterpret_cast<const char*>(p),reinterpret_cast<const char*>(p)+n); if(last) eof=true; } cv.notify_one(); }
    void close(){ { std::lock_guard<std::mutex> g(m); eof=true; } cv.notify_one(); }
protected:
    int_type underflow() override {
        if(gptr()<egptr()) return traits_type::to_int_type(*gptr());
        std::unique_lock<std::mutex> g(m); cv.wait(g,[&]{ return rd<data.size() || eof; });
        if(rd>=data.size()) return traits_type::eof();
        chunk.assign(data.begin()+std::ptrdiff_t(rd),data.end()); rd=data.size(); g.unlock();
        setg(chunk.data(),chunk.data(),chunk.data()+chunk.size());
        return traits_type::to_int_type(*gptr());
    }
};
// v0.55: threads of one encode (LX_THREADS, default 2): the in-process INF analysis decode runs alongside the quant
// loop and a few independent per-frame loops are split in two. 1 = everything in the calling thread.
static int lx_threads(){ static const int n=[](){ const char* q=std::getenv("LX_THREADS"); return q?std::max(1,std::min(2,std::atoi(q))):2; }(); return n; }
static double g_rate_fine_oct = 0.0;
#include "FBR/rate_model.hpp"
#include "rate/laplace_entropy.hpp"
#include "synthesis/sfc.hpp"
#include "ext/sidecoder.hpp"
#include "MDCT/block_switch.hpp"

#ifndef LX_SFC_SEL_MODE
#define LX_SFC_SEL_MODE 12
#endif

#ifndef LX_FEAR_TC_MODE
#define LX_FEAR_TC_MODE 17
#endif

#ifndef LX_FEAR_V4_GAIN
#define LX_FEAR_V4_GAIN 1.0
#endif

#ifndef LX_SFC_TONE_MODE
// production default: normalized target-energy-weighted FEAR distortion.
// 20 s / 128 kbit/s sweep: robust winner on all eight validation tracks.
#define LX_SFC_TONE_MODE 1
#endif
#ifndef LX_PREC_RES_MODE
#define LX_PREC_RES_MODE 0
#endif
#ifndef LX_SFC_AUX_MODE
#define LX_SFC_AUX_MODE 0
#endif
#ifndef LX_PREC_RATE_MUL
#define LX_PREC_RATE_MUL 4.0
#endif

using namespace pulsar;
using namespace pulsar_bs;
using namespace lx_nsmdct;
using Clock=std::chrono::steady_clock;

namespace {
static std::filesystem::path path_from_utf8(const char* value){
    const auto* first=reinterpret_cast<const char8_t*>(value);
    return std::filesystem::path(std::u8string(first,first+std::strlen(value)));
}

static void notify_output_updated(const std::filesystem::path& path) noexcept{
#if defined(_WIN32)
    // Explorer and Media Player cache properties and thumbnails by pathname.
    // Tell the shell that a newly written (or overwritten) VOX file must be
    // queried again through the LX-VOXEL property/thumbnail handler.
    SHChangeNotify(SHCNE_UPDATEITEM,
        SHCNF_PATHW | SHCNF_FLUSHNOWAIT,
        path.c_str(),nullptr);
#else
    (void)path;
#endif
}

static inline double lx_fear_loga(double lf,double iso,double meanlf){
    const double c=lf-meanlf;
    const double h=2.0*std::sqrt(iso)/(1.0+std::sqrt(iso));
    // Isotropy may shape FEAR contrast, but it is not an audibility term.
    // The former +log(iso)/h offset could suppress sparse/tonal, unmasked
    // bands by tens of dB after FEAR had already identified them as audible.
    return meanlf+h*c;
}
constexpr double SR=48000.0;
constexpr int MODEL_SUPERFRAME=32;

static inline int scale_predict(const std::vector<uint16_t>& s,size_t f,int b){
    if(f==0 && b==0)return 0;
    if(f==0)return int(s[size_t(b-1)]);
    if(b==0)return int(s[(f-1)*ERB_BANDS]);
    const int left=int(s[f*ERB_BANDS+size_t(b-1)]);
    const int top =int(s[(f-1)*ERB_BANDS+size_t(b)]);
    const int tl  =int(s[(f-1)*ERB_BANDS+size_t(b-1)]);
    // JPEG-LS median edge predictor: median(left,top,left+top-tl).
    if(tl>=std::max(left,top))return std::min(left,top);
    if(tl<=std::min(left,top))return std::max(left,top);
    return left+top-tl;
}


static inline uint32_t zigzag_i32(int32_t x){
    return x>=0 ? uint32_t(x)<<1 : (uint32_t(-int64_t(x))<<1)-1u;
}
constexpr float INV_SQRT2=0.7071067811865475244f;
enum class StereoMode:uint8_t{LR=0,MS=1};

// Energy-preserving high-band Intensity Stereo.  Bands 40..47 are eligible.
// The shared shape is radial, |S_i|=sqrt(L_i^2+R_i^2), so stereo reduction
// cannot erase spectral energy through L/R projection cancellation.  One
// 6-bit L/R energy angle is shared by each adjacent 2-ERB pair.  Activation
// is mask-weighted RD (metric 2), not a hard signal threshold.  No
// signal-dependent branch is introduced in coefficient hot loops.
constexpr int IS_MAX_BANDS = 8;
constexpr int IS_FIRST_BAND = ERB_BANDS - IS_MAX_BANDS;
constexpr int IS_ANGLE_BITS = 2; // legacy syntax default; optional path is runtime-configurable
constexpr float LX_PI = 3.14159265358979323846f;

// research Intensity Stereo controls.  These are process-constant research
// parameters: no signal-dependent branches are introduced in coefficient hot loops.
static inline int is_style_cfg(){return 10;}
static inline int is_metric_cfg(){
    static const int v=[](){const char*p=::lxvoxel_release_env("LX_IS_METRIC");return std::clamp(p?std::atoi(p):24,1,26);}();return v;
}
static inline int is_bits_cfg(){return 6;}
static inline int is_code_count_cfg(){
    const int st=is_style_cfg(); return (st==2||st==4||st==6)?1:((st==9||st==10)?(IS_MAX_BANDS/2):IS_MAX_BANDS);
}
static inline uint8_t quantize_is_angle_bits(float theta,int bits){
    if(bits==0) return 0; // zero-sideinfo profile: fixed Mid axis
    if(bits==1) return uint8_t(theta>=0.0f); // {-45,+45} degrees
    const int L=1<<bits;
    // Nested projective grid, anchored on the canonical L/M/S axes.
    // bits=2: {-45,0,+45,+90}; each added bit bisects the angular cells.
    const float u=theta*(float(L)/LX_PI)+float(L/2-1);
    int q=int(std::floor(u+0.5f)); q%=L; if(q<0)q+=L; return uint8_t(q);
}
static inline float decode_is_angle_bits(uint8_t q,int bits){
    if(bits==0) return 0.25f*LX_PI;
    if(bits==1) return q ? 0.25f*LX_PI : -0.25f*LX_PI;
    const int L=1<<bits;
    return (float(int(q)-(L/2-1)))*(LX_PI/float(L));
}
static inline uint32_t pack_is_angle_byte(const std::array<uint8_t,ERB_BANDS>&q){
    const int st=is_style_cfg(), bits=is_bits_cfg();
    if(bits==0)return 0u;
    const uint32_t mask=(uint32_t(1)<<bits)-1u; uint32_t v=0;
    if(st==2||st==4||st==6) return uint32_t(q[IS_FIRST_BAND])&mask;
    if(st==9||st==10){
        for(int g=0;g<IS_MAX_BANDS/2;++g) v|=(uint32_t(q[IS_FIRST_BAND+2*g])&mask)<<(bits*g);
        return v;
    }
    for(int j=0;j<IS_MAX_BANDS;++j) v|=(uint32_t(q[IS_FIRST_BAND+j])&mask)<<(bits*j);
    return v;
}
static const std::array<float,1024> LX_SHADOW_LOG2_MANT=[](){
    std::array<float,1024> t{};
    for(size_t i=0;i<t.size();++i){
        const double x=1.0+(double(i)+0.5)/1024.0;
        t[i]=float(std::log2(x));
    }
    return t;
}();

static inline double shadow_signed_integer_bits(double q) noexcept{
    const uint32_t m=uint32_t(std::llabs((long long)q));
    const uint32_t x=1u+(m<<1);
    const float xf=float(x);
    const uint32_t u=std::bit_cast<uint32_t>(xf);
    const uint32_t e=(u>>23)-127u;
    const uint32_t idx=(u>>13)&1023u;
    return double(e)+double(LX_SHADOW_LOG2_MANT[idx]);
}

static inline double qlap_entropy_pc(double l1,int dim,double delta){
    if(dim<=0 || !(l1>0.0) || !(delta>0.0)) return 0.0;
    const double bs=l1/double(dim), d=delta/bs;
    if(d>80.0) return 0.0;
    const double r=std::exp(-d), q=std::exp(-0.5*d);
    const double p0=1.0-q, B=0.5*(1.0-r)*std::exp(0.5*d), S=0.5*q;
    const double T=S/std::max(1.0-r,std::numeric_limits<double>::min());
    double H=0.0;
    if(p0>0.0) H-=p0*std::log2(p0);
    if(S>0.0 && B>0.0 && r>0.0) H-=2.0*(S*std::log2(B)+T*std::log2(r));
    return std::max(H,0.0);
}


// SFC transport: bits [5:3] of the control byte carry active-band cardinality k.
// The mask is coded by its combinatorial rank among C(8,k) subsets, so payload
// length is derived exactly from k and gain precision; bits [7:6] remain reserved.
struct SfcFrameDecision {
    uint16_t nbits=0;
    uint8_t mask=0;
    std::array<uint8_t,lx_sfc::SFC_BANDS> gain{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> ar_k1{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> ar_k2{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> tilt{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> mode{}; // v0.15: 0=pSFC prediction, 1=fSFC folding from b-1
    std::array<uint8_t,lx_sfc::SFC_BANDS> ifc_on{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> ifc_mode{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> ifc_pos{};
    std::array<uint8_t,lx_sfc::SFC_BANDS> ifc_amp{};
};

static inline uint8_t quantize_is_angle(float theta){return quantize_is_angle_bits(theta,is_bits_cfg());}

struct IntensityAxisF { float cosine, sine; };
struct IntensityAxisD { double cosine, sine; };

// The transmitted intensity angle is a finite codebook value.  Decode its
// trigonometric axis once per process instead of evaluating sin/cos repeatedly
// in quantization and reconstruction hot paths.
static inline IntensityAxisF intensity_axis_f(uint8_t code){
    static const auto table=[](){
        std::array<IntensityAxisF,256> t{};
        for(unsigned q=0;q<t.size();++q){
            const float angle=decode_is_angle_bits(uint8_t(q),is_bits_cfg());
            t[q]={std::cos(angle),std::sin(angle)};
        }
        return t;
    }();
    return table[code];
}
static inline int is_shape_mode_cfg(){
    static const int v=[](){const char* p=::lxvoxel_release_env("LX_IS_SHAPE_MODE");return p?std::atoi(p):1;}();
    return v;
}
static inline float intensity_shape_sample(float L,float R,uint8_t code,float sa,float sb,float delta){
    const int m=is_shape_mode_cfg();
    if(m==0) return sa*L+sb*R;
    const auto ax=intensity_axis_f(code);
    const float p=ax.cosine*L+ax.sine*R;
    const float e=L*L+R*R;
    if(m==1) return std::copysign(std::sqrt(std::max(e,0.0f)),p==0.0f?1.0f:p);
    if(m==2) return sa*L+sb*R; // normalized merge uses style 11 weights
    if(m==3){
        const float r2=std::max(0.0f,e-p*p);
        const float q2=delta*delta*(1.0f/12.0f);
        const float alpha=r2/(r2+q2+std::numeric_limits<float>::min());
        return std::copysign(std::sqrt(std::max(0.0f,p*p+alpha*r2)),p==0.0f?1.0f:p);
    }
    return sa*L+sb*R;
}

static inline IntensityAxisD intensity_axis_d(uint8_t code){
    static const auto table=[](){
        std::array<IntensityAxisD,256> t{};
        for(unsigned q=0;q<t.size();++q){
            const double angle=double(decode_is_angle_bits(uint8_t(q),is_bits_cfg()));
            t[q]={std::cos(angle),std::sin(angle)};
        }
        return t;
    }();
    return table[code];
}

#if defined(__linux__)
#else
#endif


static inline void deinterleave_local(const float* src,size_t n,float* L,float* R){
    size_t i=0;
#if defined(__AVX2__)
    for(;i+8<=n;i+=8){
        const __m256 a=_mm256_loadu_ps(src+2*i);
        const __m256 b=_mm256_loadu_ps(src+2*i+8);
        const __m256 l0=_mm256_shuffle_ps(a,b,_MM_SHUFFLE(2,0,2,0));
        const __m256 r0=_mm256_shuffle_ps(a,b,_MM_SHUFFLE(3,1,3,1));
        _mm256_storeu_ps(L+i,_mm256_castpd_ps(_mm256_permute4x64_pd(_mm256_castps_pd(l0),_MM_SHUFFLE(3,1,2,0))));
        _mm256_storeu_ps(R+i,_mm256_castpd_ps(_mm256_permute4x64_pd(_mm256_castps_pd(r0),_MM_SHUFFLE(3,1,2,0))));
    }
#elif defined(__SSE4_1__) || defined(LXVOXEL_SSE41)
    for(;i+4<=n;i+=4){
        const __m128 a=_mm_loadu_ps(src+2*i);
        const __m128 b=_mm_loadu_ps(src+2*i+4);
        _mm_storeu_ps(L+i,_mm_shuffle_ps(a,b,_MM_SHUFFLE(2,0,2,0)));
        _mm_storeu_ps(R+i,_mm_shuffle_ps(a,b,_MM_SHUFFLE(3,1,3,1)));
    }
#elif defined(LXVOXEL_NEON) || defined(__ARM_NEON) || defined(__ARM_NEON__)
    for(;i+4<=n;i+=4){
        const float32x4x2_t lr=vld2q_f32(src+2*i);
        vst1q_f32(L+i,lr.val[0]);
        vst1q_f32(R+i,lr.val[1]);
    }
#endif
    for(;i<n;++i){L[i]=src[2*i];R[i]=src[2*i+1];}
}


// ERB Group Vectors (EGV)
// -----------------------
// 2048/1024/512/256 blocks use 16/8/4/2 contiguous ERB groups.
// The intermediate tables form a dyadic hierarchy in transform duration.
//
// Groups terminate only on the canonical 48-band boundaries.  The partition is
// fixed bitstream geometry, not a signal-dependent decision.
//
// The EGV itself is one stereo D_n vector.  Until FEAR-delta shaping is enabled,
// its dyadic scale is the dimension-weighted geometric-volume equivalent of the
// old per-ERB scales:
//
//   bpc_EGV = sum_b n_b*bpc_b / sum_b n_b
//
// This preserves the first-order log cell volume represented by the old cells
// while replacing their Cartesian product by one higher-dimensional D_n cell.
struct EgvRange { uint8_t b0, b1; }; // [b0,b1)

inline constexpr std::array<EgvRange,16> EGV_LONG = {{
    { 0,19}, {19,26}, {26,30}, {30,33},
    {33,35}, {35,37}, {37,39}, {39,40},
    {40,41}, {41,42}, {42,43}, {43,44},
    {44,45}, {45,46}, {46,47}, {47,48}
}};

inline constexpr std::array<EgvRange,8> EGV_1024 = {{
    { 0,26}, {26,33}, {33,37}, {37,40},
    {40,42}, {42,44}, {44,46}, {46,48}
}};

inline constexpr std::array<EgvRange,4> EGV_SHORT = {{
    {0,34}, {34,41}, {41,45}, {45,48}
}};

inline constexpr std::array<EgvRange,2> EGV_256 = {{
    {0,30}, {30,48}
}};


// 0.376287 dB FEAR-delta grid: 16 fractional steps per octave.
// Integer octave scaling remains implicit in q via powers of two; only the
// 4-bit fractional phase r must be carried per ERB for decoder reconstruction.
inline constexpr std::array<float,16> LX_DELTA_FRAC16 = {{
    1.000000000f, 1.044273782f, 1.090507733f, 1.138788635f,
    1.189207115f, 1.241857812f, 1.296839555f, 1.354255547f,
    1.414213562f, 1.476826146f, 1.542210825f, 1.610490332f,
    1.681792831f, 1.756252160f, 1.834008086f, 1.915206561f
}};
static_assert(sizeof(LX_DELTA_FRAC16)==64);


static inline int stereo_detector_cfg(){static const int v=[](){const char*p=::lxvoxel_release_env("LX_STEREO_DETECTOR");return p?std::atoi(p):4;}();return v;}

// SGC experimental controls: per-band stereo geometry correction after
// quantization/TNS inversion and before SFC.  Runtime-only for sweeps.
static inline int sgc_enable_cfg(){static const int v=[](){const char*p=::lxvoxel_release_env("LX_SGC_ENABLE");return p?std::atoi(p):1;}();return v;}

struct Result{uint64_t bytes=0;double mse=0,energy=0;size_t frames=0,b1024=0,b512=0,b256=0,ms=0,is_frames=0,is_bands=0;uint64_t is_side_bits=0,sfc_bits=0;size_t sfc_frames=0;uint64_t prec_bins=0,prec_coords=0;double entropy_ns=0;uint64_t entropy_symbols=0;float effective_bpc=0.0f;uint64_t tns_side_bits=0,tns_frames=0;bool rate_saturated=false;double tfbr_target_kbps=0.0,kkt_mu=0.0,kkt_C=0.0;};

// Frame-level state consumed by FBR. LX-FEAR owns local psychoacoustics;
// FBR uses only the resulting frame pressure and centered temporal structure.
struct FbrFrameFeature {
    float fear_loggeo=0.0f;
    float fear_novelty=0.0f;
    float fear_signed_novelty=0.0f;
    float log_qabs=0.0f;
    float dim=0.0f;
};


struct LXTransientFeatures {
    float peak = 1.0f;
    float hp_peak = 1.0f;
    float tv = 0.0f;
    float hp_tv = 0.0f;
    float rise = 0.0f;
    float coarse_mask = 0.0f;
    float duty = 1.0f;
    float hp_duty = 1.0f;
    float pair_e = 0.0f;      // largest energy of two adjacent 128-sample cells
    float pair_h = 0.0f;      // the same for the first-difference (high-pass) energy
};

// Largest two-cell energy in the K_LONG samples before `st` (interleaved stereo, needs K_LONG+1 samples of history).
// Reference level for the novelty test of the block decision.
static inline void lx_pair_history(const float* st,float& pe,float& ph) {
    constexpr int TCELLS = K_LONG/128;
    float e[TCELLS], h[TCELLS];
    const float* p=st-2*K_LONG;
    float pl=p[-2], pr=p[-1];
    for(int c=0;c<TCELLS;++c){
        float se=0.0f,sh=0.0f;
        for(int i=0;i<128;++i){
            const float l=p[0],r=p[1]; p+=2;
            const float dl=l-pl,dr=r-pr;
            se+=l*l+r*r; sh+=dl*dl+dr*dr; pl=l; pr=r;
        }
        e[c]=se; h[c]=sh;
    }
    pe=0.0f; ph=0.0f;
    for(int c=0;c+1<TCELLS;++c){ pe=std::max(pe,e[c]+e[c+1]); ph=std::max(ph,h[c]+h[c+1]); }
}

// Periodicity of the high-pass envelope in the 2048 samples around a block that starts at `st` (interleaved stereo;
// needs 513 samples before and 1536 after): energy of the first difference of the mid signal in cells of 16 samples,
// normalised autocorrelation over lags of 48..1024 samples, value at its most prominent maximum (0 if the maximum
// rises less than 0.3 above the preceding minimum). A pulse train of a low tone gives 0.6..1, music mostly below 0.5.
static inline float lx_envelope_periodicity(const float* st) {
    constexpr int CELL=16, NC=2048/CELL, KMAX=1024/CELL, KMIN=3;
    float e[NC]; const float* p=st-2*512; float pm=0.5f*(p[-2]+p[-1]);
    double mean=0.0;
    for(int c=0;c<NC;++c){ float s=0.0f; for(int i=0;i<CELL;++i){ const float m=0.5f*(p[0]+p[1]); p+=2; const float d=m-pm; pm=m; s+=d*d; } e[c]=s; mean+=double(s); }
    mean/=double(NC); double r0=0.0;
    for(int c=0;c<NC;++c){ e[c]-=float(mean); r0+=double(e[c])*e[c]; }
    if(!(r0>1.0e-30)) return 0.0f;
    double runmin=1.0,best=0.0,bestr=0.0;
    for(int k=1;k<=KMAX;++k){
        double s=0.0; for(int c=0;c+k<NC;++c) s+=double(e[c])*e[c+k];
        const double r=s/r0*double(NC)/double(NC-k);
        runmin=std::min(runmin,r);
        if(k>=KMIN){ const double prom=r-runmin; if(prom>best){ best=prom; bestr=r; } }
    }
    return best>=0.3?float(bestr):0.0f;
}

// First 128-sample cell of the next `ncell` cells from `st` whose two-cell energy (plain or first difference) exceeds
// `thr` times the largest two-cell energy of the K_LONG samples in front of that cell; -1 if there is none.
// Interleaved stereo; needs K_LONG+1 samples of history and (ncell+1)*128 samples ahead.
static inline int lx_onset_cell(const float* st,int ncell,float thr) {
    constexpr int HC = K_LONG/128, MAXC = 24;
    ncell=std::min(ncell,MAXC);
    float e[HC+MAXC+1], h[HC+MAXC+1];
    const float* p=st-2*K_LONG;
    float pl=p[-2], pr=p[-1];
    const int nc=HC+ncell+1;
    for(int c=0;c<nc;++c){
        float se=0.0f,sh=0.0f;
        for(int i=0;i<128;++i){
            const float l=p[0],r=p[1]; p+=2;
            const float dl=l-pl,dr=r-pr;
            se+=l*l+r*r; sh+=dl*dl+dr*dr; pl=l; pr=r;
        }
        e[c]=se; h[c]=sh;
    }
    const float tiny=std::numeric_limits<float>::min();
    for(int c=0;c<ncell;++c){
        float re=0.0f,rh=0.0f;
        for(int j=c;j+1<c+HC;++j){ re=std::max(re,e[j]+e[j+1]); rh=std::max(rh,h[j]+h[j+1]); }
        const float ce=e[c+HC]+e[c+HC+1], ch=h[c+HC]+h[c+HC+1];
        if(ce>thr*(re+tiny) || ch>thr*(rh+tiny)) return c;
    }
    return -1;
}

// LX-VOXEL temporal geometry detector: 16 x 128-sample cells over the
// prospective 2048-sample long block. It measures temporal concentration and
// non-stationarity directly; no LPC, recursive masking scan or tone search.
static inline LXTransientFeatures lx_transient_features_2048(const float* L,const float* R) {
    constexpr int TCELLS = K_LONG/128;
    static_assert(TCELLS >= 2);
    alignas(64) float e[TCELLS], h[TCELLS];
    float prevL=L[-1], prevR=R[-1];
    float sumE=0.0f,sumH=0.0f,maxE=0.0f,maxH=0.0f;
    for(int c=0;c<TCELLS;++c){
        float se=0.0f,sh=0.0f;
#if defined(__AVX2__)
        __m256 ae=_mm256_setzero_ps(), ah=_mm256_setzero_ps();
        const int base=c*128;
        int i=0;
        for(;i<128;i+=8){
            const __m256 l=_mm256_loadu_ps(L+base+i);
            const __m256 r=_mm256_loadu_ps(R+base+i);
            const __m256 lp=(base+i==0)
                ? _mm256_set_ps(L[base+i+6],L[base+i+5],L[base+i+4],L[base+i+3],L[base+i+2],L[base+i+1],L[base+i],prevL)
                : _mm256_loadu_ps(L+base+i-1);
            const __m256 rp=(base+i==0)
                ? _mm256_set_ps(R[base+i+6],R[base+i+5],R[base+i+4],R[base+i+3],R[base+i+2],R[base+i+1],R[base+i],prevR)
                : _mm256_loadu_ps(R+base+i-1);
            ae=_mm256_fmadd_ps(l,l,ae); ae=_mm256_fmadd_ps(r,r,ae);
            const __m256 dl=_mm256_sub_ps(l,lp), dr=_mm256_sub_ps(r,rp);
            ah=_mm256_fmadd_ps(dl,dl,ah); ah=_mm256_fmadd_ps(dr,dr,ah);
        }
        alignas(32) float te[8],th[8]; _mm256_store_ps(te,ae); _mm256_store_ps(th,ah);
        for(int k=0;k<8;++k){se+=te[k];sh+=th[k];}
#else
        const int base=c*128;
        for(int i=0;i<128;++i){
            const float l=L[base+i],r=R[base+i];
            const float dl=l-prevL,dr=r-prevR;
            se+=l*l+r*r; sh+=dl*dl+dr*dr;
            prevL=l;prevR=r;
        }
#endif
#if defined(__AVX2__)
        prevL=L[c*128+127];prevR=R[c*128+127];
#endif
        e[c]=se;h[c]=sh;sumE+=se;sumH+=sh;maxE=std::max(maxE,se);maxH=std::max(maxH,sh);
    }
    const float tiny=std::numeric_limits<float>::min();
    LXTransientFeatures f;
    f.peak=float(TCELLS)*maxE/(sumE+tiny);
    for(int c=0;c+1<TCELLS;++c){ f.pair_e=std::max(f.pair_e,e[c]+e[c+1]); f.pair_h=std::max(f.pair_h,h[c]+h[c+1]); }
    f.hp_peak=float(TCELLS)*maxH/(sumH+tiny);
    float tv=0.0f,htv=0.0f,rise=0.0f;
    for(int c=0;c<TCELLS-1;++c){
        const float de=2.0f*(e[c+1]-e[c])/(e[c+1]+e[c]+tiny);
        const float dh=2.0f*(h[c+1]-h[c])/(h[c+1]+h[c]+tiny);
        tv += std::fabs(de);
        htv+= std::fabs(dh);
        const float re=std::max(de,0.0f);
        rise+=re;
    }
    f.tv=tv*(1.0f/float(TCELLS-1));f.hp_tv=htv*(1.0f/float(TCELLS-1));
    f.rise=rise*(2.0f/float(TCELLS-1));
    float srE=0.0f,srH=0.0f;
    for(int c=0;c<TCELLS;++c){srE+=std::sqrt(std::max(e[c],0.0f));srH+=std::sqrt(std::max(h[c],0.0f));}
    f.duty=(srE*srE)/(float(TCELLS)*sumE+tiny);
    f.hp_duty=(srH*srH)/(float(TCELLS)*sumH+tiny);
    // Coarse bidirectional masking on the 16 high-pass energy cells.
    // a=b=1/4: short memory matched to the 128-sample cell grid.
    float fw[TCELLS],bw[TCELLS],m=0.0f,mx=0.0f;
    for(int c=0;c<TCELLS;++c){m=h[c]+0.25f*m;fw[c]=0.75f*m;}
    m=0.0f;
    for(int c=TCELLS-1;c>=0;--c){m=fw[c]+0.25f*m;bw[c]=0.75f*m;mx=std::max(mx,bw[c]);}
    const float g=std::sqrt((sumH*(1.0f/float(TCELLS)))*mx+tiny);
    float cm=0.0f;
    for(int c=0;c<TCELLS;++c)cm+=std::sqrt(g/(bw[c]+tiny));
    f.coarse_mask=cm*(1.0f/float(TCELLS));
    return f;
}

struct EncoderStaticTables {
    ErbLayoutN<K_LONG>  eL;
    ErbLayoutN<K_1024>  e1024;
    ErbLayoutN<K_SHORT> eS;
    ErbLayoutN<K_256>   e256;
    Fear48N<K_LONG>  fL;
    Fear48N<K_1024>  f1024;
    Fear48N<K_SHORT> fS;
    Fear48N<K_256>   f256;
    lx_fear_v4::Static fear4;
    VariableLowOverlapMDCT lap;
    DCT4Ortho<1024> dLong, dLongR;
    DCT4Ortho<768> d1024, d1024R;
    DCT4Ortho<512>  dShort, dShortR;
    DCT4Ortho<384>  d256, d256R;
    struct IfcAtomBand { int n=0; std::vector<float> a,a2; };
    std::array<IfcAtomBand,lx_sfc::SFC_BANDS> ifcL{},ifc1024{},ifcS{},ifc256{};

    EncoderStaticTables(){
        eL.init(SR);e1024.init(SR);eS.init(SR);e256.init(SR);
        fL.init(SR,eL,100.0);f1024.init(SR,e1024,100.0);fS.init(SR,eS,100.0);f256.init(SR,e256,100.0);
        // FEAR-v4's fixed physical-Hz lattice is the 512-domain lattice.
        fear4.init(eS);
        // IFC atoms depend only on codec geometry.  Build all 4x16 normalized
        // Gabor vectors once, outside the song hot path.
        auto build_ifc=[&](const auto& e,auto& bank){
            for(int j=0;j<lx_sfc::SFC_BANDS;++j){
                const int b=lx_sfc::SFC_FIRST_BAND+j,n=e.edge[b+1]-e.edge[b];
                auto& q=bank[j]; q.n=n; const size_t total=size_t(lx_sfc::SFC_IFC_FILTERS*lx_sfc::SFC_IFC_POSITIONS*n); q.a.resize(total); q.a2.resize(total);
                for(int m=0;m<lx_sfc::SFC_IFC_FILTERS;++m)for(int pp=0;pp<lx_sfc::SFC_IFC_POSITIONS;++pp){
                    float* dst=q.a.data()+size_t(m*lx_sfc::SFC_IFC_POSITIONS+pp)*size_t(n);
                    double ee=std::numeric_limits<double>::min();
                    for(int i=0;i<n;++i){const float v=lx_sfc::ifc_gabor_sample(uint8_t(m),uint8_t(pp),i,n);dst[i]=v;ee+=double(v)*v;}
                    const float inv=float(1.0/std::sqrt(ee)); const size_t off=size_t(m*lx_sfc::SFC_IFC_POSITIONS+pp)*size_t(n); for(int i=0;i<n;++i){dst[i]*=inv;q.a2[off+size_t(i)]=dst[i]*dst[i];}
                }
            }
        };
        build_ifc(eL,ifcL); build_ifc(e1024,ifc1024); build_ifc(eS,ifcS); build_ifc(e256,ifc256);
    }
};

// Product tables/twiddles are codec constants. Construct them lazily so a
// runtime-dispatch build initializes only the selected scalar/AVX2 variant.
static EncoderStaticTables& encoder_tables(){
    static EncoderStaticTables tables;
    return tables;
}



// Encoder hot path is split textually to keep translation-unit source modules readable.
// These .inl files are included at namespace scope; preprocessing reconstructs the
// exact original encode() definition, so there is no ABI/runtime/inlining change.
#include "encode_core_part1.inl"
#include "encode_core_part2.inl"

} // namespace

#if defined(LXVOXEL_ENCODER_VARIANT)
extern "C" int LXVOXEL_ENCODER_ENTRY(int argc,char**argv){
#else
static int main_impl(int argc,char**argv){
#endif
    // Deliberately do not pin to CPU0: on VMs/shared hosts CPU0 carries disproportionate scheduler/IRQ load.
    if(argc>1 && (std::strcmp(argv[1],"--help")==0 || std::strcmp(argv[1],"-h")==0)){
        std::cout
            << "LX-VOXEL encoder\n"
            << "usage:\n"
            << "  lxvoxel-enc INPUT --kbps RATE [OUTPUT.voxel]\n"
            << "  lxvoxel-enc INPUT --kbps RATE -o OUTPUT.voxel [options]\n"
            << "  lxvoxel-enc INPUT.f32 --kbps RATE [RECON.f32|-] [OUTPUT.voxel]\n\n"
            << "INPUT is a FLAC, WAV (also RF64/BW64) or AIFF/AIFF-C file: mono or stereo, 8 to 384 kHz, integer PCM\n"
            << "of 8 to 32 bits or float. The format is taken from the first bytes of the file, not from its name,\n"
            << "and the encoder decodes it itself on every platform. Whatever is not 48 kHz stereo is converted with\n"
            << "LXSRC. A name ending in .f32, .raw or .pcm is raw interleaved float32 at 48 kHz stereo. INPUT \"-\"\n"
            << "reads stdin: FLAC, WAV or AIFF if it starts like one, raw float32 otherwise.\n\n"
            << "Without an output name a FLAC, WAV or AIFF input is written next to itself as INPUT.voxel; raw input\n"
            << "writes a file only when it is named. Every tag and picture of the input goes into the .voxel: from FLAC\n"
            << "the Vorbis comments and all pictures, from WAV and AIFF an ID3 chunk (text and pictures), LIST/INFO and\n"
            << "the AIFF text chunks.\n\n"
            << "RATE is the audio rate in kbit/s, a whole number of at least 16: the LX stream itself (superframes, noise\n"
            << "fill and stereo parameters). The container (packet framing, about 0.24 kbit/s), tags and covers come on\n"
            << "top, as Ogg, OpusTags and pictures do for Opus. The default encode is one pass and lands near RATE;\n"
            << "--exact-fbr hits it.\n\n"
            << "output options:\n"
            << "  -o, --output FILE   output .voxel path (\"-\" writes the file to stdout)\n"
            << "  --recon FILE        also write what the decoder will produce, as raw stereo float32\n"
            << "  --no-metadata       do not import tags or cover art\n\n"
            << "covers (the .voxel format stores JPEG XL only: a JPEG is repacked through JPEG XL's lossless JPEG\n"
            << "recompression, smaller and restorable bit for bit; PNG and BMP are decoded and coded as lossless\n"
            << "JPEG XL; JPEG XL stays as it is. Every picture of the input is taken over, the front cover first):\n"
            << "  --cover FILE        cover picture: JPEG, PNG, BMP or JPEG XL; replaces the imported ones;\n"
            << "                      may be given several times\n"
            << "  --cover-type N      picture type of the next --cover (3 front, 4 back, 6 media, 0 other)\n"
            << "  --no-cover          store no cover\n"
            << "  --cover-as FMT      jxl-lossless (default) or jxl-lossy\n"
            << "  --jxl-distance D    distance for jxl-lossy (default 1.0)\n\n"
            << "stereo mode:\n"
            << "  --mono       force the mono core (no stereo parameters)\n"
            << "  --ps         force the mono core with parametric stereo (--mono --ps is the same)\n"
            << "  --stereo     force the stereo core (25 kbit/s or more)\n"
            << "  Default: below 32 kbit/s mono core + parametric stereo, from 32 the stereo core.\n"
            << "  Mono songs (L = R) use the mono core.\n\n"
            << "runtime dispatch:\n"
            << "  --cpu-info           print the selected SSE4.1, AVX2+FMA, or NEON encoder path\n"
            << "  LXVOXEL_FORCE_BASELINE=1 forces the x86 SSE4.1 baseline for diagnostics\n"
            << "  LX_THREADS=1         encode in one thread (default 2)\n\n"
            << "rate-control modes:\n"
            << "  (default)    one pass: global noncausal perceptual allocation over the whole file. The audio lands\n"
            << "               near RATE, not exactly on it (typically within a few per cent)\n"
            << "  --exact-fbr  repeat the encode, moving only the common scale, until the audio is at most 0.3 % below\n"
            << "               RATE (1 to 3 passes, 2.5 on average: about 2.5 times the encode time)\n"
            << "  --verify     decode the finished file once more and compare with the encoder's own decode (slower)\n";
        return 0;
    }

    if(argc<2) throw std::runtime_error("missing input file; use --help for syntax");
    const std::filesystem::path input_path=path_from_utf8(argv[1]);
    // raw float32 by name, or stdin: the positional names are RECON and OUTPUT, and no file is written unless named
    const bool named_raw=lxio::is_raw_path(input_path);
    if(!(argc>3 && std::strcmp(argv[2],"--kbps")==0)) throw std::runtime_error("missing --kbps RATE; use --help for syntax");
    const float bpc=14.0f;
    float target_kbps=std::stof(argv[3]);
    const int argi=4;
    // The mono core needs at least 16 kbit/s.
    if(!(target_kbps>=lxvoxel_profile::min_kbps()))
        throw std::runtime_error("bit rate below 16 kbit/s: LX-VOXEL needs at least 16 kbit/s (mono core)");
    lxvoxel_profile::kbps()=target_kbps;

    // v0.64.2: the default is one pass, and the file lands near the rate. --exact-fbr repeats the encode until the
    // file is in [RATE - 0.3 %, RATE]; up to v0.64.1 that loop always ran. v0.64.3 removed --fbr (two whole-track
    // probes before the exact loop): same size window and the same quality as --exact-fbr at 1.5 to 2.5 times its time.
    bool exact_fbr=false;
    // Stereo switches: --ps is the mono core with parametric stereo, with or without --mono beside it; --mono alone is
    // the mono core without stereo parameters.
    bool want_mono=false, want_ps=false, want_stereo=false;
    // v0.55: the second, stand-alone decode that checks the INF trailer costs a quarter of the encode time and only
    // guards against encoder bugs; --verify runs it. The output file is the same either way.
    bool verify_inf=false;
    bool import_metadata=true;
    std::vector<std::pair<std::string,int>> cover_files; int next_cover_type=-1; bool no_cover=false;
    lxvoxel::container::img::Target cover_target=lxvoxel::container::img::T_JXL_LOSSLESS; double jxl_distance=1.0;
    std::optional<std::filesystem::path> explicit_output;
    std::optional<std::filesystem::path> explicit_recon;
    std::vector<const char*> positional;
    for(int i=argi;i<argc;++i){
        if(std::strcmp(argv[i],"--exact-fbr")==0) exact_fbr=true;
        else if(std::strcmp(argv[i],"--fbr")==0) throw std::runtime_error("--fbr was removed in v0.64.3; use --exact-fbr (same file size window, faster)");
        else if(std::strcmp(argv[i],"--verify")==0) verify_inf=true;
        else if(std::strcmp(argv[i],"--mono")==0) want_mono=true;
        else if(std::strcmp(argv[i],"--ps")==0) want_ps=true;
        else if(std::strcmp(argv[i],"--stereo")==0) want_stereo=true;
        else if(std::strcmp(argv[i],"--hybrid")==0) throw std::runtime_error("--hybrid was removed in v0.64.3; use --ps (mono core + parametric stereo) or --stereo");
        else if((std::strcmp(argv[i],"-o")==0 || std::strcmp(argv[i],"--output")==0) && i+1<argc)
            explicit_output=path_from_utf8(argv[++i]);
        else if(std::strcmp(argv[i],"--recon")==0 && i+1<argc)
            explicit_recon=path_from_utf8(argv[++i]);
        else if(std::strcmp(argv[i],"--no-metadata")==0) import_metadata=false;
        else if(std::strcmp(argv[i],"--cover")==0 && i+1<argc){ cover_files.emplace_back(argv[i+1],next_cover_type); ++i; next_cover_type=-1; }
        else if(std::strcmp(argv[i],"--cover-type")==0 && i+1<argc) next_cover_type=std::atoi(argv[++i]);
        else if(std::strcmp(argv[i],"--no-cover")==0) no_cover=true;
        else if(std::strcmp(argv[i],"--cover-as")==0 && i+1<argc){
            ++i;
            if(!lxvoxel::container::img::parse_target(argv[i],cover_target)) throw std::runtime_error(std::string("--cover-as: unknown format ")+argv[i]+" (jxl-lossless or jxl-lossy)");
        }
        else if(std::strcmp(argv[i],"--jxl-distance")==0 && i+1<argc) jxl_distance=std::atof(argv[++i]);
        else if(argv[i][0]=='-' && argv[i][1]!='\0') throw std::runtime_error(std::string("unknown option: ")+argv[i]);
        else positional.push_back(argv[i]);
    }
    if(target_kbps!=std::floor(target_kbps))
        throw std::runtime_error("--kbps must be a whole number (e.g. 24, not 24.1)");
    if(want_stereo && (want_mono || want_ps)) throw std::runtime_error("--stereo cannot be combined with --mono or --ps");
    if(want_ps) lxvoxel_profile::stereo_mode()=2; else if(want_mono) lxvoxel_profile::stereo_mode()=1; else if(want_stereo) lxvoxel_profile::stereo_mode()=3;
    if(target_kbps<lxvoxel_profile::stereo_min_kbps() && lxvoxel_profile::stereo_mode()==3)
        throw std::runtime_error("--stereo needs 25 kbit/s or more; below that LX-VOXEL codes mono + parametric stereo (--ps) or --mono");

    std::optional<std::filesystem::path> recon_path=explicit_recon;
    std::optional<std::filesystem::path> vox_path=explicit_output;
    if(!named_raw){
        if(positional.size()==1 && !vox_path) vox_path=path_from_utf8(positional[0]);
        else if(positional.size()>=2){
            if(!recon_path && std::strcmp(positional[0],"-")!=0)
                recon_path=path_from_utf8(positional[0]);
            if(!vox_path) vox_path=path_from_utf8(positional[1]);
        }
        if(!vox_path){ vox_path=input_path; vox_path->replace_extension(".voxel"); }
    }else{
        if(!recon_path && positional.size()>0 && std::strcmp(positional[0],"-")!=0)
            recon_path=path_from_utf8(positional[0]);
        if(!vox_path && positional.size()>1)
            vox_path=path_from_utf8(positional[1]);
    }
    if(positional.size()>2) throw std::runtime_error("too many positional output paths");
    const bool vox_stdout=vox_path && vox_path->native().size()==1 && vox_path->native()[0]=='-';
    if(vox_stdout) std::cout.rdbuf(std::cerr.rdbuf());   // stdout carries the .voxel bytes; statistics go to stderr

    auto io0=Clock::now();
    auto input=lxio::read_audio_input(input_path);
    const size_t nf=input.interleaved.size();
    // A mono song (L = R, or the side signal at least 60 dB below the mid) gets the mono core without stereo
    // parameters, unless a stereo mode was chosen on the command line.
    bool input_mono=false;
    {
        double em=0.0, es=0.0;
        for(size_t i=0;i+1<nf;i+=2){ const double l=input.interleaved[i], r=input.interleaved[i+1];
            em+=(l+r)*(l+r); es+=(l-r)*(l-r); }
        input_mono = es<=em*1e-6;
        lxvoxel_profile::width_db()=float(10.0*std::log10(std::max(es,1e-30)/std::max(em,1e-30)));
        lxvoxel_profile::tonality_db()=lx_ps::tonality_db(input.interleaved.data(),nf/2);
        if(input_mono && lxvoxel_profile::stereo_mode()==0) lxvoxel_profile::stereo_mode()=1;
    }
    if(input.format!=lxio::InputFormat::raw || input_mono || (target_kbps<lxvoxel_profile::mono_max_kbps())){
        std::cerr<<"input: ";
        if(input.format!=lxio::InputFormat::raw)
            std::cerr<<lxio::format_name(input.format)<<", "<<input.source_bits<<(input.source_float?" bit float, ":" bit, ");
        std::cerr<<input.source_rate<<" Hz, "<<(input.source_channels==1?"mono file":"stereo file")
                 <<(input.source_rate!=48000?", resampled to 48000 Hz (LXSRC)":"")
                 <<(input_mono?", mono content":"")<<", stereo width "<<std::lround(lxvoxel_profile::width_db())<<" dB -> "
                 <<(lxvoxel_profile::mono()?(lxvoxel_profile::ps()?"mono core + parametric stereo":"mono core"):"stereo core")<<"\n";
    }
    lxvoxel::metadata::Metadata imported_metadata;
    if(import_metadata){
        // Tags never stop an encode: a damaged tag block costs the tags, not the audio.
        const bool from_stdin=input_path.native().size()==1 && input_path.native()[0]=='-';
        if(input.format==lxio::InputFormat::flac && !from_stdin){
            try{ imported_metadata=lxvoxel::metadata::read_flac(input_path); }
            catch(const std::exception& e){ std::cerr<<"warning: tags not imported ("<<e.what()<<")\n"; }
        }
        // WAV/AIFF: an ID3 chunk first (it carries more), then LIST/INFO and the AIFF text for keys it lacks
        if(!input.id3.empty()) lxvoxel::metadata::read_id3v2(input.id3.data(),input.id3.size(),imported_metadata);
        for(const auto& tag:input.tags){
            bool have=false;
            for(const auto& t:imported_metadata.tags) if(t.first==tag.first){ have=true; break; }
            if(!have) lxvoxel::metadata::import_tag(imported_metadata,tag.first,tag.second);
        }
        // TRACKNUMBER "1/12" becomes TRACKNUMBER 1 and TRACKTOTAL 12 (the Vorbis-comment way); ENCODER names this
        // encoder instead of the program that wrote the input
        auto& tg=imported_metadata.tags;
        auto has_key=[&](const char* k){ for(const auto& t:tg) if(t.first==k) return true; return false; };
        for(const char* k:{"TRACKNUMBER","DISCNUMBER"}){
            for(size_t j=0;j<tg.size();++j){
                if(tg[j].first!=k) continue;
                const size_t sl=tg[j].second.find('/');
                if(sl==std::string::npos) continue;
                std::string total=tg[j].second.substr(sl+1);
                tg[j].second.resize(sl);
                const char* tk=k[0]=='T'?"TRACKTOTAL":"DISCTOTAL";
                if(!total.empty() && !has_key(tk)) tg.insert(tg.begin()+std::ptrdiff_t(j)+1,{tk,total});
            }
        }
        tg.erase(std::remove_if(tg.begin(),tg.end(),[](const auto& t){ return t.first=="ENCODER" || t.second.empty(); }),tg.end());
        tg.emplace_back("ENCODER","LX-VOXEL " LXVOXEL_VERSION_STRING);
    }
    {
        // v0.65: the covers of the container, JPEG XL only, converted once here (not in every --exact-fbr pass)
        namespace ci=lxvoxel::container::img;
        std::vector<lxvoxel::container::Cover> covers;
        if(cover_target==ci::T_JXL_LOSSY && jxl_distance<=0.0) cover_target=ci::T_JXL_LOSSLESS;
        if(!no_cover){
            if(!cover_files.empty()){
                // pictures named on the command line: a failure stops the encode
                for(const auto& cf:cover_files){
                    std::ifstream f(path_from_utf8(cf.first.c_str()),std::ios::binary);
                    if(!f) throw std::runtime_error("cannot read cover "+cf.first);
                    std::vector<uint8_t> b((std::istreambuf_iterator<char>(f)),std::istreambuf_iterator<char>());
                    lxvoxel::container::Cover c; std::string err;
                    if(!ci::to_jxl(b,cover_target,jxl_distance,c,err)) throw std::runtime_error(cf.first+": "+err);
                    c.picture_type=uint8_t(cf.second>=0?cf.second:(covers.empty()?3:0));
                    covers.push_back(std::move(c));
                }
            } else if(import_metadata){
                // every picture of the input, the front cover first; one that cannot be converted is left out
                std::vector<lxvoxel::metadata::CoverArt> src=imported_metadata.pictures;
                if(src.empty() && imported_metadata.has_cover) src.push_back(imported_metadata.cover);
                std::stable_partition(src.begin(),src.end(),[](const lxvoxel::metadata::CoverArt& a){ return a.picture_type==3; });
                for(const auto& p:src){
                    if(p.data.empty()) continue;
                    lxvoxel::container::Cover c; std::string err;
                    if(ci::to_jxl(p.data,cover_target,jxl_distance,c,err)){
                        c.picture_type=uint8_t(p.picture_type); c.description=p.description;
                        covers.push_back(std::move(c));
                    } else std::cerr<<"warning: a picture of the input is not stored ("<<err<<")\n";
                }
            }
        }
        lxvoxel::container::encoder_covers()=std::move(covers);
    }
    const size_t ns=nf/2;double dur=double(ns)/48000.0;
    // v0.57 low-rate mode: parametric stereo from the original, then the core gets M = (L+R)/2 in both channels.
    std::vector<uint8_t> ps_payload; lx_ps::Stats ps_stats;
    if(lxvoxel_profile::mono()){
        if(lxvoxel_profile::ps()){
            lx_ps::Params pp;
            ps_payload=lx_ps::analyse(input.interleaved.data(),ns,pp,&ps_stats);
            imported_metadata.ext_ps=ps_payload;
        }
        float* x=input.interleaved.data();
        for(size_t t=0;t<ns;++t){ const float m=0.5f*(x[2*t]+x[2*t+1]); x[2*t]=m; x[2*t+1]=m; }
    }
    const double ps_kbps=8.0*double(ps_payload.size())/std::max(dur,1e-9)/1000.0;
    const float* p=input.interleaved.data();

    auto io1=Clock::now();
    std::vector<float> recon;
    const bool want_recon=recon_path.has_value();
    const double bd=std::sqrt(12.0/double(K_LONG))*std::exp2(-double(bpc));
    // The INF extension is budgeted inside the nominal rate.
    const bool inf_on=lxvoxel_profile::inf_rate() && vox_path.has_value();
    float inf_budget=lxvoxel_profile::inf_budget_kbps();
    const float nominal_kbps=target_kbps;   // the rate of the complete file, extension trailer included
    {   // v0.47 TNS: encoder settings from the rate profile; its side information travels with INF, so no INF = no TNS
        auto& tc=lx_tns::config(); tc=lx_tns::Config{};
        lxvoxel_profile::tns_config(tc.lo,tc.order,tc.res,tc.nsplit,tc.split,tc.v2,tc.lagwin,tc.coef_bits,tc.per,tc.per_nov);
        tc.order=std::max(1,std::min(4,tc.order)); tc.res=std::max(2,std::min(6,tc.res));
        if(!inf_on || tc.v2<1) tc.lo=99;
    }
    if(inf_on) target_kbps=std::max(4.f,target_kbps-inf_budget);
    if(!ps_payload.empty()) target_kbps=std::max(4.f,target_kbps-float(ps_kbps));   // v0.57: the PS trailer is exact and known
    float encode_target_kbps=target_kbps;
    const double probe0_kbps=0.0,probe1_kbps=0.0;   // statistics fields of the removed --fbr probes
    auto t0=Clock::now();

    std::unique_ptr<vox_beta::Writer> vw; auto make_writer=[&](){ if(vox_path){vw=std::make_unique<vox_beta::Writer>(ns,float(bd),0);if(lxvoxel_profile::mono())vw->set_mono();vw->set_metadata(imported_metadata);} };
    uint64_t vox_bytes=0, inf_bytes=0; size_t inf_frames=0; uint64_t inf_syms=0;
    int top100=0, top_att0=-1, top_att1=-1;   // v0.51 blind extension above the coded range
    int floor64=lxvoxel_profile::inf_floor_level64(); float floor_fmin=lxvoxel_profile::inf_floor_fmin_hz();   // v0.51 floor fill
    if(!inf_on) floor64=0;
    bool floor_long=lxvoxel_profile::inf_floor_long_only();
    const int floor_ctx=lxvoxel_profile::inf_floor_ctx(), floor_empty64=lxvoxel_profile::inf_floor_empty64();   // v0.64.5
    if(inf_on){ float hz=lxvoxel_profile::inf_top_hz();
        top100=(hz>20000.f && hz<=23500.f)?int(hz/100.f+0.5f):0; }
    // One complete encode at the physical core target `enc_target`: core stream, extension pass, file on disk.
    auto encode_pass=[&](float enc_target)->Result{
    make_writer(); vox_bytes=0; inf_bytes=0; inf_frames=0; inf_syms=0;
    if(inf_on){ auto& xc=lx_inf::control(); xc.origL.clear(); xc.origR.clear(); lx_tns::captured().clear(); xc.capture=true; xc.qfeed.clear(); xc.qfeed_on=true; xc.top100=top100; for(int h=0;h<2;++h){ xc.topHi[h]=0.0; xc.topSrc[h]=0.0; } }
    // Header fields that are known only after analysis + allocation (top extension from the captured levels, floor fill).
    auto set_tail_fields=[&](vox_beta::Writer& w){
        if(inf_on && top100>0){ top_att0=top_att1=-1;
            if(lx_inf::top_ramp_for(lx_inf::control().topHi,lx_inf::control().topSrc,top_att0,top_att1)) w.set_top_extension(top100,top_att0,top_att1); }
        if(floor64>0) w.set_floor_fill(floor64,int(floor_fmin/100.f+0.5f),floor_long,floor_ctx,floor_empty64);
    };
    // INF pass 2: decode the core stream in-process, derive the per-group energy indices from the
    // original spectra against the exact decoder state, range-code them and store them in the trailer.
    auto inf_begin=[&](){
        lx_inf::Params ep; ep.q=lxvoxel_profile::inf_q(); ep.max=lxvoxel_profile::inf_max_db(); ep.bands=lxvoxel_profile::inf_bands(); ep.fillmin=lxvoxel_profile::inf_fillmin(); ep.tslots=lxvoxel_profile::inf_tslots();
        { const auto& tc=lx_tns::config(); ep.tns_lo=tc.lo; ep.tns_order=tc.order; ep.tns_res=tc.res; ep.tns_nsplit=tc.nsplit; for(int i=0;i<3;++i) ep.tns_split[i]=tc.split[i]; }
        inf_frames=lx_inf::control().origL.size();
        lx_inf::begin_analyse(ep);
        lx_inf::control().spectra_only=!verify_inf;   // the PCM of this decode is only needed for --verify
        return ep;
    };
    // v0.55: the analysis decode runs in a second thread on the superframes as the quant loop emits them
    // (header + superframes stream through an in-memory pipe). LX_THREADS=1 keeps the sequential order.
    static const bool overlap_on=lx_threads()>1;
    lx_inf::Params ep; lxvoxel::DecodedAudio dec;
    LxPipeBuf pipe; std::thread dthr; std::exception_ptr derr; bool streamed=false;
    if(vw && inf_on && overlap_on){
        vw->set_stream([&](const uint8_t* b,size_t n,bool last){ pipe.put(b,n,last); },
                       [&](vox_beta::Writer& w){
                           set_tail_fields(w); ep=inf_begin(); streamed=true;
                           dthr=std::thread([&]{ try{ std::istream is(&pipe); (void)lxvoxel::decode_stream(is,dec); } catch(...){ derr=std::current_exception(); } });
                       });
    }
    Result r;
    try{ r=encode(p,ns,bpc,want_recon?&recon:nullptr,vw.get(),enc_target,target_kbps); }
    catch(...){ pipe.close(); if(dthr.joinable()) dthr.join(); lx_inf::control().capture=false; lx_inf::control().qfeed_on=false; throw; }
    lx_inf::control().capture=false;
    if(vw && vw->streaming()) vw->stream_end();
    pipe.close();
    if(dthr.joinable()) dthr.join();
    if(derr) std::rethrow_exception(derr);
    if(vw){
        if(!streamed){ set_tail_fields(*vw); vox_bytes=vw->write(*vox_path); }
        if(inf_on){
            if(!streamed){ ep=inf_begin(); (void)lxvoxel::decode_file(*vox_path,dec); }
            inf_syms=lx_inf::control().nsym;
            const size_t used=lx_inf::control().pos;
            auto ext=lx_inf::end_analyse();
            { auto& xc=lx_inf::control(); xc.qfeed_on=false; std::vector<lx_inf::Control::QFrame>().swap(xc.qfeed); }
            if(used!=inf_frames) throw std::runtime_error("INF analysis frame mismatch");
            auto md=imported_metadata; md.ext_inf=ext; inf_bytes=ext.size()+ps_payload.size();   // v0.57: the PS trailer counts like INF
            vw->set_metadata(md);
            vox_bytes=vw->write(*vox_path);
            // self-check: the stand-alone decode path (trailer -> range decoder) must reproduce pass 2 bit-exactly
            if(verify_inf){ lxvoxel::DecodedAudio chk; (void)lxvoxel::decode_file(*vox_path,chk);
              if(!ps_payload.empty()){ dec.metadata.ext_ps=ps_payload; lxvoxel::apply_ps(dec); }   // v0.57: same upmix code as decode_file
              if(chk.pcm.size()!=dec.pcm.size() || std::memcmp(chk.pcm.data(),dec.pcm.data(),dec.pcm.size()*sizeof(float))!=0)
                  throw std::runtime_error("INF self-check failed: decoder output differs from encoder analysis"); }
            auto& xc=lx_inf::control(); std::vector<std::vector<float>>().swap(xc.origL); std::vector<std::vector<float>>().swap(xc.origR);
        }
    }
    return r;
    };
    // v0.55: the first pass already starts at the measured median common-scale offset of the exact-rate result
    // (bench/rate_calib.py: one pass with offset 0 lands at +11 % at 48 kbit/s, -2..-3 % at 160..224, +4 % at 512).
    // The allocation itself stays that of the R339 rate model, which the low-rate profile is tuned to: a recalibrated
    // rate model hit the rate as well but cost 0.27 LXP at 48 kbit/s (36 of 40 hold songs), the offset costs nothing.
    {
        double f0=[](double kb){
            static constexpr double R[19]={32,40,48,56,64,72,80,96,112,128,144,160,192,224,256,320,384,448,512};
            static constexpr double F[19]={-0.6034,-0.4261,-0.1652,-0.1250,-0.0815,-0.0535,-0.0565,0.0011,0.0182,0.0343,
                                           0.0423,0.0704,0.0712,0.0877,0.0149,-0.0116,-0.0784,-0.1049,-0.1514};
            if(kb<=R[0]) return F[0]; if(kb>=R[18]) return F[18];
            int i=1; while(R[i]<kb) ++i;
            const double t=std::log(kb/R[i-1])/std::log(R[i]/R[i-1]); return F[i-1]+t*(F[i]-F[i-1]); }(double(nominal_kbps));
        g_rate_fine_oct=f0;
    }
    // v0.64.2, one pass (the default): the pass starts at the median offset at which --exact-fbr ends, by kind of
    // core, because the file is final after it (24 dev excerpts per rate, bench/results/efbr_kalib.json). With the
    // table above alone, one pass landed 55 % above the rate at 16 kbit/s (mono core), 28 % above at 24 and 4 to 5 %
    // below from 64 to 96. --exact-fbr keeps the start above: its files are those of v0.64.1.
    if(!exact_fbr){
        static constexpr double RM[16]={16,18,20,22,24,26,28,31,32,40,48,64,96,128,192,256};
        static constexpr double FM[16]={-1.4084,-1.2457,-1.1297,-1.0446,-0.9591,-0.8776,-0.8076,-0.7206,-0.6929,-0.4466,-0.1076,0.1896,0.6974,1.0447,1.4356,1.5883};
        static constexpr double RS[19]={32,40,48,56,64,72,80,96,112,128,144,160,192,224,256,320,384,448,512};
        static constexpr double FS[19]={-0.5527,-0.3816,-0.1487,-0.0645,0.0001,0.0347,0.0215,0.0840,0.0638,0.0343,0.0207,-0.0137,-0.0028,0.0225,-0.0387,-0.0369,-0.0784,-0.1015,-0.1606};
        const auto tab=[](const double* R,const double* F,int n,double kb){
            if(kb<=R[0]) return F[0]; if(kb>=R[n-1]) return F[n-1];
            int i=1; while(R[i]<kb) ++i;
            const double t=std::log(kb/R[i-1])/std::log(R[i]/R[i-1]); return F[i-1]+t*(F[i]-F[i-1]); };
        const double kb=double(nominal_kbps);
        g_rate_fine_oct= lxvoxel_profile::mono()? tab(RM,FM,16,kb) : tab(RS,FS,19,kb);
    }
    auto r=encode_pass(encode_target_kbps);
    // Exact file rate (--exact-fbr): core + extension must land in [nominal - 0.3 %, nominal].
    // (The one-pass rate model misses by up to a few per cent, and the extension size is only known after the encode.)
    // v0.52: the allocation of the first pass stays, and only the common scale moves (g_rate_fine_oct, octaves). The
    // file rate is a smooth, rising function of it; moving the core target instead changes the step codes, which are
    // whole 1/16 octaves, so the rate moved in stairs of 1..4 % and a few files could not be brought into the window.
    // Secant steps, the first with the measured median slope; once both sides of the window are known, the next value
    // stays between.
    int rate_passes=1;
    if(vw && exact_fbr){
        const auto file_kbps=[&](){ return 8.0*double(vox_bytes+inf_bytes)/dur/1000.0; };
        const double aim=double(nominal_kbps)*0.9985;
        const double t_cur=double(encode_target_kbps);
        double k_cur=file_kbps(), k_prev=0.0;
        double f_cur=g_rate_fine_oct, f_prev=0.0, f_lo=-1.0e9, f_hi=1.0e9;   // f_lo: rate below the window, f_hi: above (v0.55: starts at the first-pass offset)
        for(;rate_passes<12;++rate_passes){
            if(k_cur<=double(nominal_kbps) && k_cur>=double(nominal_kbps)*0.997) break;
            if(k_cur<double(nominal_kbps)) f_lo=std::max(f_lo,f_cur); else f_hi=std::min(f_hi,f_cur);
            // v0.55: first step with the measured median slope (file rate per octave of the common scale, relative
            // to the nominal rate; 24 dev excerpts): 0.65 at 48 kbit/s down to 0.25 at 384 (was a fixed 0.35).
            const double slope0=[](double kb){
                static constexpr double R[7]={48,64,96,128,192,256,384}, S[7]={0.651,0.557,0.406,0.370,0.309,0.267,0.251};
                if(kb<=R[0]) return S[0]; if(kb>=R[6]) return S[6];
                int i=1; while(R[i]<kb) ++i;
                const double t=std::log(kb/R[i-1])/std::log(R[i]/R[i-1]); return S[i-1]+t*(S[i]-S[i-1]); }(double(nominal_kbps));
            double slope=slope0*double(nominal_kbps);
            if(rate_passes>1 && f_cur!=f_prev){ slope=(k_cur-k_prev)/(f_cur-f_prev); slope=std::clamp(slope,0.05*double(nominal_kbps),3.0*double(nominal_kbps)); }
            double f_new=f_cur+std::clamp((aim-k_cur)/slope,-1.0,1.0);
            if(f_lo>-1.0e8 && f_hi<1.0e8 && !(f_new>f_lo && f_new<f_hi)) f_new=0.5*(f_lo+f_hi);
            if(r.rate_saturated && f_new>f_cur) break;      // transparent material: more bits cannot be spent
            f_prev=f_cur; k_prev=k_cur; f_cur=f_new; g_rate_fine_oct=f_cur;
            r=encode_pass(float(t_cur)); k_cur=file_kbps();
        }
    }
    const double rate_fine_final=g_rate_fine_oct;   // common-scale offset of the final pass (statistics)
    g_rate_fine_oct=0.0;
    auto t1=Clock::now();
    if(vw){
        if(vox_stdout){
#if defined(_WIN32)
            _setmode(_fileno(stdout),_O_BINARY);
#endif
            const std::string& m=lxvoxel::metadata::memory_vox();
            if(std::fwrite(m.data(),1,m.size(),stdout)!=m.size() || std::fflush(stdout)!=0) throw std::runtime_error(".voxel stdout write failed");
        } else notify_output_updated(*vox_path);
    }
    if(want_recon){std::ofstream fo(*recon_path,std::ios::binary);fo.write((const char*)recon.data(),std::streamsize(recon.size()*sizeof(float)));}double sec=std::chrono::duration<double>(t1-t0).count();
    const double io_ms=std::chrono::duration<double,std::milli>(io1-io0).count();
    ErbLayoutN<K_LONG> _el;_el.init(SR);ErbLayoutN<K_1024> _e1024;_e1024.init(SR);ErbLayoutN<K_SHORT> _es;_es.init(SR);ErbLayoutN<K_256> _e256;_e256.init(SR);
    const size_t nlong=r.frames-r.b1024-r.b512-r.b256;
    const double _dims=2.0*(double(nlong)*_el.coded_bins()+double(r.b1024)*_e1024.coded_bins()+double(r.b512)*_es.coded_bins()+double(r.b256)*_e256.coded_bins());
#if defined(__AVX2__)
    const char* cpu_path="avx2+fma";
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
    const char* cpu_path="neon";
#else
    const char* cpu_path="sse4.1";
#endif
    std::cout<<std::setprecision(10)<<"cpu_path="<<cpu_path<<" fbr_mode="<<(exact_fbr?"exact":"fast")<<" bpc="<<r.effective_bpc<<" target_kbps="<<target_kbps<<" encode_target_kbps="<<encode_target_kbps<<" probe0_kbps="<<probe0_kbps<<" probe1_kbps="<<probe1_kbps<<" rate_passes="<<rate_passes<<" rate_fine_oct="<<rate_fine_final<<" kbps="<<8.0*r.bytes/dur/1000.0<<" io_ms="<<io_ms<<" encode_s="<<sec<<" RT="<<dur/sec
             <<" frames="<<r.frames<<" block1024="<<nlong<<" block768="<<r.b1024<<" block512="<<r.b512<<" block384="<<r.b256
             <<" header_bits="<<(4*r.frames+r.is_side_bits)<<" MS="<<r.ms<<" LR="<<(r.frames-r.ms)
             <<" IS_frames="<<r.is_frames<<" IS_bands="<<r.is_bands<<" IS_side_bits="<<r.is_side_bits
             <<" SFC_frames="<<r.sfc_frames<<" SFC_payload_bits="<<r.sfc_bits<<" PREC_bins="<<r.prec_bins<<" PREC_coords="<<r.prec_coords
             <<" spectral_MSE="<<(r.mse/_dims)<<" spectral_SNR_dB="<<10*std::log10(r.energy/r.mse)
             <<" rans_ns_per_symbol="<<(r.entropy_symbols?r.entropy_ns/double(r.entropy_symbols):0.0)
             <<" rans_symbols="<<r.entropy_symbols
             <<" top_att="<<top_att0<<"/"<<top_att1<<" floor64="<<floor64<<" inf_frames="<<inf_frames<<" inf_symbols="<<inf_syms<<" inf_kbps="<<8.0*double(inf_bytes)/dur/1000.0<<" mono="<<int(lxvoxel_profile::mono())<<" ps_kbps="<<ps_kbps<<" ps_frames="<<ps_stats.frames<<" ps_iid_bits="<<ps_stats.iid_bits<<" ps_icc_bits="<<ps_stats.icc_bits<<(vox_bytes?" vox_kbps=":"")<<(vox_bytes?8.0*double(vox_bytes)/dur/1000.0:0.0)<<"\n";
    return 0;
}

#if !defined(LXVOXEL_ENCODER_VARIANT) && defined(_WIN32)
int wmain(int argc,wchar_t**wide_argv){
    std::vector<std::string> utf8_args;
    std::vector<char*> argv;
    utf8_args.reserve(size_t(argc)); argv.reserve(size_t(argc));
    for(int i=0;i<argc;++i){
        const int bytes=WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,wide_argv[i],-1,nullptr,0,nullptr,nullptr);
        if(bytes<=0){std::cerr<<"error: invalid Unicode command line\n";return 2;}
        std::string value(size_t(bytes),'\0');
        if(WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,wide_argv[i],-1,value.data(),bytes,nullptr,nullptr)<=0){
            std::cerr<<"error: cannot convert Unicode command line\n";return 2;
        }
        value.resize(size_t(bytes-1));
        utf8_args.push_back(std::move(value));
    }
    for(auto& value:utf8_args)argv.push_back(value.data());
#elif !defined(LXVOXEL_ENCODER_VARIANT)
int main(int argc,char**argv){
#endif
#if !defined(LXVOXEL_ENCODER_VARIANT)
    try {
#if defined(_WIN32)
        return main_impl(argc,argv.data());
#else
        return main_impl(argc,argv);
#endif
    }
    catch(const std::exception& e){ std::cerr<<"error: "<<e.what()<<"\n"; return 2; }
    catch(...){ std::cerr<<"error: unknown fatal exception\n"; return 3; }
}
#endif
