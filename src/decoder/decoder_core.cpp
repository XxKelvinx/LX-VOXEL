#include <array>
#include <bit>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__i386__) || defined(__x86_64__) || defined(_M_IX86) || defined(_M_X64)
#include <immintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64) || defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#endif

#include "bitstream/format.hpp"
#include "decoder/decoder_core.hpp"
#include "decoder/inf_fill.hpp"
#include "ext/tns.hpp"
#include "quant/tile.hpp"
#include "synthesis/sfc.hpp"
#include "ext/sidecoder.hpp"
#include "MDCT/block_switch.hpp"

using namespace pulsar;
using namespace pulsar_bs;
using namespace lx_nsmdct;

namespace {
constexpr int MODEL_SUPERFRAME=32;
constexpr float INV_SQRT2=0.7071067811865475244f;
constexpr int IS_MAX_BANDS=8;
constexpr int IS_FIRST_BAND=ERB_BANDS-IS_MAX_BANDS;
constexpr float LX_PI=3.14159265358979323846f;
constexpr int IS_ANGLE_LEVELS=256; // storage for runtime codebooks
struct EgvRange { uint8_t b0,b1; };
inline constexpr std::array<EgvRange,16> EGV_LONG = {{{0,19},{19,26},{26,30},{30,33},{33,35},{35,37},{37,39},{39,40},{40,41},{41,42},{42,43},{43,44},{44,45},{45,46},{46,47},{47,48}}};
inline constexpr std::array<EgvRange,8> EGV_1024 = {{{0,26},{26,33},{33,37},{37,40},{40,42},{42,44},{44,46},{46,48}}};
inline constexpr std::array<EgvRange,4> EGV_SHORT = {{{0,34},{34,41},{41,45},{45,48}}};
inline constexpr std::array<EgvRange,2> EGV_256 = {{{0,30},{30,48}}};
inline constexpr std::array<float,16> LX_DELTA_FRAC16 = {{
    1.000000000f, 1.044273782f, 1.090507733f, 1.138788635f,
    1.189207115f, 1.241857812f, 1.296839555f, 1.354255547f,
    1.414213562f, 1.476826146f, 1.542210825f, 1.610490332f,
    1.681792831f, 1.756252160f, 1.834008086f, 1.915206561f
}};

// Intensity stereo: one 6-bit angle per pair of bands 40..47 (4 codes).
constexpr int IS_BITS=6, IS_CODES=IS_MAX_BANDS/2;
static inline float decode_is_angle(uint8_t q){const int L=1<<IS_BITS;return float(int(q)-(L/2-1))*(LX_PI/float(L));}
static inline uint8_t unpack_is_code(uint32_t packed,int b){const int j=b-IS_FIRST_BAND;const uint32_t mask=(uint32_t(1)<<IS_BITS)-1u;return uint8_t((packed>>(IS_BITS*(j>>1)))&mask);}

static inline int32_t unzigzag_u32(uint32_t z){return (z&1u)?-int32_t((z+1u)>>1):int32_t(z>>1);}
static inline int scale_predict(const std::vector<uint16_t>& s,size_t f,int b){
    if(f==0&&b==0)return 0; if(f==0)return int(s[size_t(b-1)]); if(b==0)return int(s[(f-1)*ERB_BANDS]);
    const int left=int(s[f*ERB_BANDS+size_t(b-1)]),top=int(s[(f-1)*ERB_BANDS+size_t(b)]),tl=int(s[(f-1)*ERB_BANDS+size_t(b-1)]);
    if(tl>=std::max(left,top))return std::min(left,top); if(tl<=std::min(left,top))return std::max(left,top); return left+top-tl;
}

static inline int lr_scale_predict(const std::vector<int16_t>& s,size_t f,int b){
    if(f==0&&b==0)return 0; if(f==0)return int(s[size_t(b-1)]); if(b==0)return int(s[(f-1)*ERB_BANDS]);
    const int left=int(s[f*ERB_BANDS+size_t(b-1)]),top=int(s[(f-1)*ERB_BANDS+size_t(b)]),tl=int(s[(f-1)*ERB_BANDS+size_t(b-1)]);
    if(tl>=std::max(left,top))return std::min(left,top); if(tl<=std::min(left,top))return std::max(left,top); return left+top-tl;
}

struct DecSfcDecision { uint8_t mask=0; std::array<uint8_t,lx_sfc::SFC_BANDS> gain{},ar_k1{},ar_k2{},tilt{},mode{},ifc_on{},ifc_mode{},ifc_pos{},ifc_amp{}; };
static bool read_exact(std::istream& f,void* p,size_t n){return bool(f.read((char*)p,std::streamsize(n)));}
static inline void read_into(std::istream& f,std::vector<uint8_t>& v,size_t n){v.resize(n);if(n&&!read_exact(f,v.data(),n))throw std::runtime_error("truncated .voxel");}

} // namespace

namespace lxvoxel {
#ifndef LXVOXEL_DECODER_ENTRY
#define LXVOXEL_DECODER_ENTRY decode_stream_variant
#endif
int LXVOXEL_DECODER_ENTRY(std::istream& f, DecodedAudio& decoded){
    vox_beta::Header vh{};if(!read_exact(f,&vh,sizeof(vh)))throw std::runtime_error("short VOX header");
    if(vh.magic!=vox_beta::MAGIC || vh.major!=vox_beta::MAJOR || (vh.minor!=vox_beta::MINOR && vh.minor!=47) ||
       vh.sample_rate!=vox_beta::SAMPLE_RATE || vh.channels!=vox_beta::CHANNELS || vh.erb_bands!=vox_beta::ERB_BANDS)
        throw std::runtime_error("unsupported VOX profile: decoder accepts current bitstream only");
    if(vh.header_bytes!=sizeof(vox_beta::Header)) throw std::runtime_error("unsupported VOX header size");
    if(vh.superframe_frames!=vox_beta::SUPERFRAME_FRAMES) throw std::runtime_error("unsupported VOX superframe geometry");
    // The decoder reads exactly the streams of the v0.57 encoder: TCQ coefficients (family 4), variable overlap (0x0100),
    // adaptive side information with the step codes in the side stream (0x0200 | 0x0400), optionally the mono core
    // (0x0800). Older syntax variants and quantiser families are rejected.
    if((vh.flags & ~uint16_t(vox_beta::FLAG_MONO))!=vox_beta::FLAGS_V057)
        throw std::runtime_error("unsupported VOX stream: written by an encoder older than LX-VOXEL v0.56 or by an unknown one");
    if(vh.reserved[0]!=0u) throw std::runtime_error("unsupported VOX stream: pitch payload (encoder older than LX-VOXEL v0.56)");
    // v0.57: flag 0x0800 = mono core. Every frame is M/S and S carries no coordinates (lx_tile::Geom::mono); INF codes
    // one channel and R is a copy of L after it. Parametric stereo, if any, is applied after the decode (ext/ps.hpp).
    const bool mono_core=(vh.flags & vox_beta::FLAG_MONO)!=0;
    lx_fill::state().nch=mono_core?1:2;
    // v0.64.3 fix: the own noise stream of the right channel starts every stream at the same value. It kept running
    // from one decode to the next in the same process: a second file decoded through the library got other noise than
    // from the command line, and in the encoder --verify failed with the stereo core up to 88 kbit/s.
    lx_fill::state().ro=0x1234567u;
    lx_side::State side_state; lx_side::Dec side_dec; std::vector<uint8_t> side_payload;
    lx_side::Cfg side_cfg; side_cfg.var_ovl=true; side_cfg.is_suffix=false; side_cfg.ang_codes=IS_CODES; side_cfg.ang_bits=IS_BITS;
    side_cfg.gain_bits=int(lx_side::GAIN_CODE_BITS); side_cfg.ar_bits=lx_sfc::SFC_AR_BITS; side_cfg.tilt_bits=lx_sfc::SFC_TILT_BITS;
    side_cfg.ifc_mode_bits=lx_sfc::SFC_IFC_FILTER_BITS; side_cfg.ifc_pos_bits=lx_sfc::SFC_IFC_POS_BITS; side_cfg.ifc_amp_bits=lx_sfc::SFC_IFC_AMP_BITS;
    // v0.46: reserved[1] is the half-overlap of the long transition.
    const int ovl_long=int(vh.reserved[1]);
    if(ovl_long<=lx_nsmdct::HALF_OVERLAP || ovl_long>K_LONG/2 || (ovl_long&1)) throw std::runtime_error("bad VOX overlap length");
    bool ovl_prev_long=false;
    // v0.51: blind extension above the coded range, see Writer::set_top_extension and lx_inf::top_bin.
    const int top100=int(vh.reserved[2]&255u), top_att0=int((vh.reserved[2]>>8)&255u), top_att1=int((vh.reserved[2]>>16)&255u);
    const bool top_on=top100>200 && top100<=235;
    // v0.51: floor fill, see Writer::set_floor_fill.
    const float floor_lvl=float(vh.reserved[3]&255u)*(1.0f/64.0f)*1.7320508f; const double floor_fmin=100.0*double((vh.reserved[3]>>8)&255u); const bool floor_long=(vh.reserved[3]&0x10000u)!=0;
    // v0.64.5: neighbourhood of the channel balance and the level in a band without any coefficient (both 0 up to minor 47)
    const int floor_ctx=int((vh.reserved[3]>>17)&7u); const float floor_empty=((vh.reserved[3]>>20)&255u)? float((vh.reserved[3]>>20)&255u)*(1.0f/64.0f)*1.7320508f : floor_lvl;
    if(vh.frame_count==0 || vh.total_samples_per_channel==0) throw std::runtime_error("empty VOX stream");
    // Each frame advances by one normative block of at most K_LONG and at
    // least K_MIN samples. These bounds prevent forged headers from causing
    // unbounded allocations before the frame syntax is parsed.
    const uint64_t max_samples_from_frames=uint64_t(vh.frame_count)*uint64_t(K_LONG);
    if(vh.total_samples_per_channel>max_samples_from_frames) throw std::runtime_error("VOX sample/frame geometry is inconsistent");
    const uint64_t max_frames_from_samples=(vh.total_samples_per_channel+uint64_t(K_MIN)-1u)/uint64_t(K_MIN)+1u;
    if(uint64_t(vh.frame_count)>max_frames_from_samples) throw std::runtime_error("VOX frame/sample geometry is inconsistent");

    ErbLayoutN<K_LONG> eL;eL.init(48000.0);ErbLayoutN<K_1024> e1024;e1024.init(48000.0);ErbLayoutN<K_SHORT> eS;eS.init(48000.0);ErbLayoutN<K_256> e256;e256.init(48000.0);
    // Decoder qstep LUT: scale codes are 4-bit fractional octaves.  Avoid
    // thousands of scalar ldexp() calls in the per-frame/per-band hot path.
    alignas(64) std::array<float,481> delta_code_f{};
    for(int sc=0;sc<=480;++sc){
        const int octave=sc>>4, fraction=sc&15;
        delta_code_f[sc]=std::ldexp(vh.base_delta*0.5f*LX_DELTA_FRAC16[fraction],octave);   // TCQ: step base_delta/2
    }
    auto edges_for=[&](BlockSize bs)->const std::array<int,ERB_BANDS+1>&{
        switch(bs){case BlockSize::Long2048:return eL.edge;case BlockSize::Medium1024:return e1024.edge;case BlockSize::Short512:return eS.edge;case BlockSize::Micro256:return e256.edge;}
        return eL.edge;
    };
    std::vector<uint16_t> scales;scales.resize(size_t(vh.frame_count)*ERB_BANDS);
    std::vector<int16_t> lr_balance_q(size_t(vh.frame_count)*ERB_BANDS,0);
    std::array<std::array<int16_t,16>,4> lr_pred_prev{};
    std::array<std::array<uint8_t,16>,4> lr_pred_valid{};
    alignas(64) std::array<float,K_LONG> cL{}, cR{};
    // R231: synthesize each completed frame while its coefficients are still hot
    // in cache.  This preserves frame order and OLA arithmetic exactly while
    // removing the cold full-song coefficient reread at end of stream.
    VariableLowOverlapMDCT invL; VariableLowOverlapMDCT invR=invL;
    decoded.sample_rate = vh.sample_rate;
    decoded.channels = vh.channels;
    decoded.samples_per_channel = vh.total_samples_per_channel;
    if(!(lx_inf::control().mode==lx_inf::ANALYSE && lx_inf::control().spectra_only)) decoded.pcm.assign(size_t(vh.total_samples_per_channel)*2u,0.0f);
    else decoded.pcm.clear();
    size_t globalFrame=0,pos=0;
    // v0.13: decoder-synchronous consecutive SFC exposure, measured in
    // longest-block support units for the zero-bit Diffuse Guard.
    std::array<double,lx_sfc::SFC_BANDS> sfc_diffuse_exposure{};
    alignas(64) std::array<int32_t,K_LONG> qa{}, qb{};
    // v0.56: holes of the frame from the integer quantiser output (1 hole, 0 coefficient, 2 not known here = the
    // float test X==0). INF uses them for files with lx_inf::Params::robust: with FMA the float spectrum of an M/S
    // band can hold rounding residues where the integers cancel, so X==0 differed between the ISA paths.
    alignas(64) std::array<uint8_t,K_LONG> zh_l{}, zh_r{};
    std::array<float,IS_ANGLE_LEVELS> is_ct{}, is_st{};
    for(unsigned q=0;q<IS_ANGLE_LEVELS;++q){
        const float th=decode_is_angle(uint8_t(q));
        is_ct[q]=std::cos(th); is_st[q]=std::sin(th);
    }

    std::vector<uint8_t> mag, sraw, lrraw;
    alignas(64) std::array<std::array<int32_t,K_LONG>,2> tile_q{};   // integer coordinates of the frame
    lx_tcq::Model tile_model; lx_tile::History tile_hist;   // persistent, encoder-synchronous
    while(globalFrame<vh.frame_count){
        const unsigned nframes=unsigned(std::min<uint64_t>(MODEL_SUPERFRAME,uint64_t(vh.frame_count)-uint64_t(globalFrame)));
        struct HeaderBitReader {
            std::istream& f; uint64_t acc=0; unsigned bits=0;
            uint32_t get(unsigned n){
                while(bits<n){uint8_t b=0;if(!read_exact(f,&b,1))throw std::runtime_error("truncated compact superframe header");acc|=uint64_t(b)<<bits;bits+=8;}
                const uint64_t mask=(uint64_t(1)<<n)-1u;const uint32_t v=uint32_t(acc&mask);acc>>=n;bits-=n;return v;
            }
            void align(){acc=0;bits=0;}
        } hb{f};
        const uint32_t payload_bytes=hb.get(17u);
        // superframe header: 17-bit payload size, then the size of the side stream as 4-bit length and mantissa. The
        // sizes of the other streams are the first symbols of the side stream.
        const uint32_t sn=hb.get(4u);
        const uint32_t side_stream_bytes=sn<=1u?sn:((uint32_t(1)<<(sn-1u))|hb.get(sn-1u));
        hb.align();
        if(side_stream_bytes>payload_bytes) throw std::runtime_error("bad side stream length");
        read_into(f,side_payload,size_t(payload_bytes));
        side_dec.init(side_payload.data(),side_payload.data()+side_stream_bytes);
        uint32_t sz[5]{}; lx_side::code_sizes(side_dec,side_state,sz,false);
        const uint64_t known=uint64_t(side_stream_bytes)+uint64_t(sz[2])+uint64_t(sz[3])+uint64_t(sz[4]);
        if(known>payload_bytes) throw std::runtime_error("bad compact superframe lengths");
        if(sz[4]!=0u) throw std::runtime_error("unsupported VOX stream: raw magnitude escapes");
        {
            const uint8_t* sp=side_payload.data()+side_stream_bytes;
            auto take=[&](std::vector<uint8_t>& v,uint32_t n){ v.assign(sp,sp+n); sp+=n; };
            take(mag,uint32_t(uint64_t(payload_bytes)-known)); take(sraw,sz[2]); take(lrraw,sz[3]);
        }
        std::array<uint8_t,MODEL_SUPERFRAME> ctrl_bs{}, ctrl_ms{}, ctrl_is{}, ctrl_ovl{};
        auto block_at=[&](unsigned lf)->BlockSize{ return BlockSize(ctrl_bs[lf]); };
        auto ovl_at=[&](unsigned lf)->bool{ return ctrl_ovl[lf]!=0; };
        std::array<DecSfcDecision,MODEL_SUPERFRAME> sfc_dec{};
        std::array<std::array<uint8_t,ERB_BANDS>,MODEL_SUPERFRAME> sgc_on{}, sgc_q{};
        std::array<uint8_t,MODEL_SUPERFRAME> is_start_dec{};
        std::array<std::array<uint8_t,ERB_BANDS>,MODEL_SUPERFRAME> is_q_dec{};
        is_start_dec.fill(uint8_t(ERB_BANDS));
        for(unsigned lf=0;lf<nframes;++lf){
            lx_side::Frame sf; lx_side::code_frame(side_dec,side_state,sf,side_cfg);
            if(std::popcount(unsigned(sf.mask))>lx_sfc::SFC_MAX_ACTIVE) throw std::runtime_error("bad SFC cardinality");
            if(sf.cpm_on) throw std::runtime_error("unsupported VOX stream: tonal line (CPM) fields");
            ctrl_bs[lf]=sf.bs; ctrl_ms[lf]=sf.ms; ctrl_is[lf]=sf.is_on; ctrl_ovl[lf]=sf.ovl;
            for(int g=0;g<lx_side::NG;++g){ sgc_on[lf][g]=sf.sgc_on[size_t(g)]; sgc_q[lf][g]=sf.sgc_q[size_t(g)]; }
            uint32_t is_ang=0;
            if(sf.is_on){
                is_start_dec[lf]=uint8_t(IS_FIRST_BAND);
                for(int g=0;g<IS_CODES && IS_BITS*g<32;++g) is_ang|=uint32_t(sf.ang[size_t(g)])<<(IS_BITS*g);
                for(int b=IS_FIRST_BAND;b<ERB_BANDS;++b) is_q_dec[lf][b]=unpack_is_code(is_ang,b);
            }
            auto& sd=sfc_dec[lf]; sd.mask=sf.mask;
            for(int j=0;j<lx_sfc::SFC_BANDS;++j){ sd.gain[j]=sf.gain[size_t(j)]; sd.mode[j]=sf.mode[size_t(j)]; sd.ar_k1[j]=sf.ar1[size_t(j)]; sd.ar_k2[j]=sf.ar2[size_t(j)]; sd.tilt[j]=sf.tilt[size_t(j)];
                sd.ifc_on[j]=sf.ifc_on[size_t(j)]; sd.ifc_mode[j]=sf.ifc_mode[size_t(j)]; sd.ifc_pos[j]=sf.ifc_pos[size_t(j)]; sd.ifc_amp[j]=sf.ifc_amp[size_t(j)]; }
        }

        const uint8_t* psr=sraw.data();const uint8_t* esr=psr+sraw.size();
        const uint8_t* plrr=lrraw.data();const uint8_t* elrr=plrr+lrraw.size();
        lx_tcq::Decoder tile_dec(mag.data(),mag.size());
        bool tile_fed=false;   // encoder analysis: the coordinates came from the quant loop (lx_inf::Control::qfeed)
        // Scale surface is decoded first, exactly as in the encoder grammar.
        for(unsigned lf=0;lf<nframes;++lf){
            size_t fi=globalFrame+lf;
            for(int b=0;b<ERB_BANDS;++b){uint8_t ss;
                {const int z=lx_side::code_step(side_dec,side_state,b,0);if(z>255)throw std::runtime_error("bad step code symbol");ss=uint8_t(z);}
                uint32_t zz=ss;if(ss==255u&&!vox_beta::get_uleb128(psr,esr,zz))throw std::runtime_error("scale raw underflow");int pred=scale_predict(scales,fi,b);const int64_t sk=int64_t(pred)+int64_t(vox_beta::SCALE_GRID)*int64_t(unzigzag_u32(zz));if(sk<0||sk>480||(sk%vox_beta::SCALE_GRID))throw std::runtime_error("scale out of range");scales[fi*ERB_BANDS+b]=uint16_t(sk);}
        }
        if(psr!=esr)throw std::runtime_error("scale stream length mismatch");

        // R332 true-independent L/R geometry, one signed scale offset per
        // active D_n EGV. Decoder reconstructs the same per-band q surface.
        for(unsigned lf=0;lf<nframes;++lf){
            const size_t fi=globalFrame+lf;
            const bool lr_frame=ctrl_ms[lf]==0;
            const int istart=int(is_start_dec[lf]);
            for(int b=0;b<ERB_BANDS;++b)lr_balance_q[fi*ERB_BANDS+size_t(b)]=0;
            if(!lr_frame)continue;
            const int bt=int(block_at(lf));
            auto decode_groups=[&](const auto& groups){
                int gi=0,left_q=0;
                for(const auto g:groups){
                    const int b0=int(g.b0),b1=std::min<int>(int(g.b1),istart);
                    if(b0>=b1){++gi;continue;}
                    uint8_t ss;
                    {const int z=lx_side::code_lr(side_dec,side_state,gi,0);if(z>255)throw std::runtime_error("bad LR step symbol");ss=uint8_t(z);}
                    uint32_t zz=ss;if(ss==255u&&!vox_beta::get_uleb128(plrr,elrr,zz))throw std::runtime_error("LR scale raw underflow");
                    int pred=left_q;
                    if(lr_pred_valid[bt][gi]){
                        const int top=int(lr_pred_prev[bt][gi]);
                        pred=(gi==0)?top:int(std::nearbyint(0.5*double(left_q+top)));
                    }
                    const int64_t q=int64_t(pred)+int64_t(unzigzag_u32(zz));
                    int qlo=-480,qhi=480;
                    for(int b=b0;b<b1;++b){
                        const int common=int(scales[fi*ERB_BANDS+size_t(b)]);
                        qlo=std::max(qlo,std::max(-common,common-480));
                        qhi=std::min(qhi,std::min(480-common,common));
                    }
                    if(q<qlo||q>qhi)throw std::runtime_error("LR scale out of range");
                    for(int b=b0;b<b1;++b)lr_balance_q[fi*ERB_BANDS+size_t(b)]=int16_t(q);
                    lr_pred_prev[bt][gi]=int16_t(q);lr_pred_valid[bt][gi]=1u;
                    left_q=q;++gi;
                }
            };
            switch(block_at(lf)){
                case BlockSize::Long2048:decode_groups(EGV_LONG);break;
                case BlockSize::Medium1024:decode_groups(EGV_1024);break;
                case BlockSize::Short512:decode_groups(EGV_SHORT);break;
                case BlockSize::Micro256:decode_groups(EGV_256);break;
            }
        }
        if(plrr!=elrr)throw std::runtime_error("LR scale stream length mismatch");

        for(unsigned lf=0;lf<nframes;++lf){
            const size_t fi=globalFrame+lf;
            const int istart_dec=int(is_start_dec[lf]);
            const auto& sfd=sfc_dec[lf];
            const auto sfc_guard_exposure=sfc_diffuse_exposure;
            const BlockSize bs=block_at(lf);
            const bool ms=ctrl_ms[lf]!=0;
            const bool isen=ctrl_is[lf]!=0;
            const int k=block_samples(bs);
            const auto& edge=edges_for(bs);const int coded=edge[ERB_BANDS];
            std::fill(zh_l.begin(),zh_l.begin()+k,uint8_t(2)); std::fill(zh_r.begin(),zh_r.begin()+k,uint8_t(2));
            std::array<float,ERB_BANDS> nf_delta{};   // per-band dequantisation step of directly coded bands (INF, floor fill)
            std::array<int,ERB_BANDS> nf_code{};      // step code of the band (floor fill skips bands at the coarsest steps)
            {
                lx_tile::Geom g{edge.data(),k,istart_dec,sfd.mask,uint8_t(0),lx_tile::cut_bins(k)};
                g.mono=mono_core;
                const lx_inf::Control& xq=lx_inf::control();
                if(xq.mode==lx_inf::ANALYSE && xq.qfeed_on){
                    if(fi>=xq.qfeed.size() || xq.qfeed[fi].nA<0) throw std::runtime_error("INF analysis: coordinates of a frame are missing");
                    xq.qfeed[fi].get(tile_q[0].data(),tile_q[1].data(),k); tile_fed=true;
                } else lx_tile::decode_frame(tile_dec,tile_model,tile_hist,g,tile_q[0],tile_q[1]);
            }
            for(int b=0;b<ERB_BANDS;++b){
                if(b==lx_sfc::SFC_FIRST_BAND && ms){
                    constexpr int NG=lx_sfc::SFC_FIRST_BAND/2;
                    for(int g=0;g<NG;++g) if(sgc_on[lf][g]){
                        const int b0=2*g,b1=b0+1,slo=edge[b0],shi=edge[b1+1];
                        double qE=0.0,d2sum=0.0;
                        for(int sb=b0;sb<=b1;++sb){
                            const int ssk=int(scales[fi*ERB_BANDS+sb]),soct=ssk>>4,sfrac=ssk&15;
                            const double sd=double(delta_code_f[std::clamp((soct<<4)|sfrac,0,480)]);
                            d2sum+=double(edge[sb+1]-edge[sb])*sd*sd;
                        }
                        for(int ii=slo;ii<shi;++ii)qE+=double(cL[ii])*cL[ii]+double(cR[ii])*cR[ii];
                        const double esum=qE+d2sum;
                        if(esum>0.0){
                            // R348 3-bit SGC: midpoint codebook
                            // +/-{1,3,5,7}/8 * theta.  Build theta/8 once with
                            // half-angle identities, then synthesize odd multiples
                            // algebraically; no atan2/sin/cos in the hot path.
                            const double ct=std::sqrt(std::clamp(qE/esum,0.0,1.0));
                            const double st=std::sqrt(std::clamp(d2sum/esum,0.0,1.0));
                            const double c2=std::sqrt(0.5*(1.0+ct));
                            const double s2=std::sqrt(0.5*(1.0-ct));
                            const double c4=std::sqrt(0.5*(1.0+c2));
                            const double s4=std::sqrt(0.5*(1.0-c2));
                            const double c8=std::sqrt(0.5*(1.0+c4));
                            const double s8=std::sqrt(0.5*(1.0-c4));
                            const double c3=c4*c8-s4*s8, s3=s4*c8+c4*s8;
                            const double c5=c2*c8-s2*s8, s5=s2*c8+c2*s8;
                            const double c7=ct*c8+st*s8, s7=st*c8-ct*s8;
                            const unsigned q=sgc_q[lf][g];const unsigned mag=(q<4u)?(7u-2u*q):(2u*q-7u);
                            double cc=c8,ss=s8;if(mag==3u){cc=c3;ss=s3;}else if(mag==5u){cc=c5;ss=s5;}else if(mag==7u){cc=c7;ss=s7;}
                            ss=std::copysign(ss,q<4u?-1.0:1.0);
                            for(int ii=slo;ii<shi;++ii){const float qx=cL[ii],qy=cR[ii];cL[ii]=float(cc*qx-ss*qy);cR[ii]=float(ss*qx+cc*qy);}
                            // v0.56 holes: the rotation (cc, ss > 0 since d2sum > 0) leaves a zero only where both inputs are zero
                            for(int ii=slo;ii<shi;++ii){const uint8_t zl=zh_l[size_t(ii)],zr=zh_r[size_t(ii)];const uint8_t z=(zl==2||zr==2)?uint8_t(2):uint8_t(zl&zr);zh_l[size_t(ii)]=z;zh_r[size_t(ii)]=z;}
                        }
                    }
                }
                const int lo=edge[b],hi=edge[b+1];
                const bool sfc_active=b>=lx_sfc::SFC_FIRST_BAND && (sfd.mask&(1u<<(b-lx_sfc::SFC_FIRST_BAND)));
                const int nch=(isen&&b>=istart_dec)?1:2;
                const int sk=int(scales[fi*ERB_BANDS+b]);const float delta=delta_code_f[std::clamp(sk,0,480)];
                const int lrq=(!ms && nch==2)?int(lr_balance_q[fi*ERB_BANDS+size_t(b)]):0;
                const float lrg=std::exp2(float(lrq)*(1.0f/16.0f));
                const float deltaA=delta*lrg,deltaB=delta/lrg;
                float ct=1.0f,st=0.0f;
                if(isen&&b>=istart_dec){ const unsigned aq=is_q_dec[lf][b]; ct=is_ct[aq]; st=is_st[aq]; }
                if(!sfc_active){
                    // directly coded band: TCQ integers times the step (base_delta/2 grid)
                    nf_delta[size_t(b)]=delta; nf_code[size_t(b)]=sk;
                    uint32_t nz=0;   // non-zero coordinates of the band (anti-collapse)
                    for(int ii=lo;ii<hi;++ii){ const int32_t v=tile_q[0][size_t(ii)]; qa[size_t(ii-lo)]=v; nz+=uint32_t(v!=0); }
                    if(nch==1){
                        int ii=lo;
#if defined(__AVX2__)
                        {
                            const __m256 vd=_mm256_set1_ps(delta),vct=_mm256_set1_ps(ct),vst=_mm256_set1_ps(st);
                            for(;ii+8<=hi;ii+=8){
                                const __m256i qv=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qa.data()+size_t(ii-lo)));
                                const __m256 a=_mm256_mul_ps(_mm256_cvtepi32_ps(qv),vd);
                                _mm256_storeu_ps(cL.data()+ii,_mm256_mul_ps(vct,a));
                                _mm256_storeu_ps(cR.data()+ii,_mm256_mul_ps(vst,a));
                            }
                        }
#elif defined(__SSE4_1__)
                        {
                            const __m128 vd=_mm_set1_ps(delta),vct=_mm_set1_ps(ct),vst=_mm_set1_ps(st);
                            for(;ii+4<=hi;ii+=4){
                                const __m128i qv=_mm_loadu_si128(reinterpret_cast<const __m128i*>(qa.data()+size_t(ii-lo)));
                                const __m128 a=_mm_mul_ps(_mm_cvtepi32_ps(qv),vd);
                                _mm_storeu_ps(cL.data()+ii,_mm_mul_ps(vct,a));
                                _mm_storeu_ps(cR.data()+ii,_mm_mul_ps(vst,a));
                            }
                        }
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
                        {
                            const float32x4_t vd=vdupq_n_f32(delta),vct=vdupq_n_f32(ct),vst=vdupq_n_f32(st);
                            for(;ii+4<=hi;ii+=4){
                                const int32x4_t qv=vld1q_s32(qa.data()+size_t(ii-lo));
                                const float32x4_t a=vmulq_f32(vcvtq_f32_s32(qv),vd);
                                vst1q_f32(cL.data()+ii,vmulq_f32(vct,a));
                                vst1q_f32(cR.data()+ii,vmulq_f32(vst,a));
                            }
                        }
#endif
                        for(;ii<hi;++ii){const float a=float(qa[size_t(ii-lo)])*delta;cL[ii]=ct*a;cR[ii]=st*a;}
                    }else{
                        for(int ii=lo;ii<hi;++ii){ const int32_t v=tile_q[1][size_t(ii)]; qb[size_t(ii-lo)]=v; nz+=uint32_t(v!=0); }
                        int ii=lo;
                        // M/S: LX-VOXEL v0.57 reconstructs with FMA in the AVX2 build exactly as written here (8 lanes and the last 1..3 bins:
                        // qa*delta fused into the sum, a remaining group of 4 bins: qb*delta fused); the SSE4.1/NEON builds round each product
                        if(ms){
#if defined(__AVX2__)
#if !defined(__FMA__)
#error "the AVX2 decoder needs FMA"
#endif
                            { const __m256 vd=_mm256_set1_ps(delta),vg=_mm256_set1_ps(INV_SQRT2);
                              for(;ii+8<=hi;ii+=8){ const size_t qi=size_t(ii-lo);
                                const __m256 qa_v=_mm256_cvtepi32_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qa.data()+qi))),bb=_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qb.data()+qi))),vd);
                                _mm256_storeu_ps(cL.data()+ii,_mm256_mul_ps(_mm256_fmadd_ps(qa_v,vd,bb),vg)); _mm256_storeu_ps(cR.data()+ii,_mm256_mul_ps(_mm256_fmsub_ps(qa_v,vd,bb),vg)); } }
                            if(ii+4<=hi){ const __m128 vd=_mm_set1_ps(delta),vg=_mm_set1_ps(INV_SQRT2); const size_t qi=size_t(ii-lo);
                                const __m128 a=_mm_mul_ps(_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qa.data()+qi))),vd),qb_v=_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qb.data()+qi)));
                                _mm_storeu_ps(cL.data()+ii,_mm_mul_ps(_mm_fmadd_ps(qb_v,vd,a),vg)); _mm_storeu_ps(cR.data()+ii,_mm_mul_ps(_mm_fnmadd_ps(qb_v,vd,a),vg)); ii+=4; }
                            for(;ii<hi;++ii){const int qi=ii-lo;const float bb=float(qb[size_t(qi)])*delta;cL[ii]=__builtin_fmaf(float(qa[size_t(qi)]),delta,bb)*INV_SQRT2;cR[ii]=__builtin_fmaf(float(qa[size_t(qi)]),delta,-bb)*INV_SQRT2;}
#else
#if defined(__SSE4_1__)
                            { const __m128 vd=_mm_set1_ps(delta),vg=_mm_set1_ps(INV_SQRT2);
                              for(;ii+4<=hi;ii+=4){ const size_t qi=size_t(ii-lo);
                                const __m128 a=_mm_mul_ps(_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qa.data()+qi))),vd),bb=_mm_mul_ps(_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qb.data()+qi))),vd);
                                _mm_storeu_ps(cL.data()+ii,_mm_mul_ps(_mm_add_ps(a,bb),vg)); _mm_storeu_ps(cR.data()+ii,_mm_mul_ps(_mm_sub_ps(a,bb),vg)); } }
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
                            { const float32x4_t vd=vdupq_n_f32(delta),vg=vdupq_n_f32(INV_SQRT2);
                              for(;ii+4<=hi;ii+=4){ const size_t qi=size_t(ii-lo);
                                const float32x4_t a=vmulq_f32(vcvtq_f32_s32(vld1q_s32(qa.data()+qi)),vd),bb=vmulq_f32(vcvtq_f32_s32(vld1q_s32(qb.data()+qi)),vd);
                                vst1q_f32(cL.data()+ii,vmulq_f32(vaddq_f32(a,bb),vg)); vst1q_f32(cR.data()+ii,vmulq_f32(vsubq_f32(a,bb),vg)); } }
#endif
                            for(;ii<hi;++ii){const int qi=ii-lo;const float a=float(qa[size_t(qi)])*delta,bb=float(qb[size_t(qi)])*delta;cL[ii]=(a+bb)*INV_SQRT2;cR[ii]=(a-bb)*INV_SQRT2;}
#endif
                        }else{
#if defined(__AVX2__)
                            { const __m256 vdA=_mm256_set1_ps(deltaA),vdB=_mm256_set1_ps(deltaB);
                              for(;ii+8<=hi;ii+=8){ const size_t qi=size_t(ii-lo);
                                _mm256_storeu_ps(cL.data()+ii,_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qa.data()+qi))),vdA)); _mm256_storeu_ps(cR.data()+ii,_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(qb.data()+qi))),vdB)); } }
#elif defined(__SSE4_1__)
                            { const __m128 vdA=_mm_set1_ps(deltaA),vdB=_mm_set1_ps(deltaB);
                              for(;ii+4<=hi;ii+=4){ const size_t qi=size_t(ii-lo);
                                _mm_storeu_ps(cL.data()+ii,_mm_mul_ps(_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qa.data()+qi))),vdA)); _mm_storeu_ps(cR.data()+ii,_mm_mul_ps(_mm_cvtepi32_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(qb.data()+qi))),vdB)); } }
#elif defined(__ARM_NEON) || defined(__ARM_NEON__)
                            { const float32x4_t vdA=vdupq_n_f32(deltaA),vdB=vdupq_n_f32(deltaB);
                              for(;ii+4<=hi;ii+=4){ const size_t qi=size_t(ii-lo);
                                vst1q_f32(cL.data()+ii,vmulq_f32(vcvtq_f32_s32(vld1q_s32(qa.data()+qi)),vdA)); vst1q_f32(cR.data()+ii,vmulq_f32(vcvtq_f32_s32(vld1q_s32(qb.data()+qi)),vdB)); } }
#endif
                            for(;ii<hi;++ii){const int qi=ii-lo;cL[ii]=float(qa[size_t(qi)])*deltaA;cR[ii]=float(qb[size_t(qi)])*deltaB;}
                        }
                    }
                    // v0.56 holes from the integers: the exact value of each reconstruction above is zero exactly then
                    if(nch==1){ for(int ii=lo;ii<hi;++ii){ const bool z=qa[size_t(ii-lo)]==0; zh_l[size_t(ii)]=uint8_t(z||ct==0.f); zh_r[size_t(ii)]=uint8_t(z||st==0.f); } }
                    else if(ms){ for(int ii=lo;ii<hi;++ii){ const int32_t x=qa[size_t(ii-lo)],y=qb[size_t(ii-lo)]; zh_l[size_t(ii)]=uint8_t(x==-y); zh_r[size_t(ii)]=uint8_t(x==y); } }
                    else { for(int ii=lo;ii<hi;++ii){ zh_l[size_t(ii)]=uint8_t(qa[size_t(ii-lo)]==0); zh_r[size_t(ii)]=uint8_t(qb[size_t(ii-lo)]==0); } }
                    if(b>=lx_sfc::SFC_FIRST_BAND){
                        if(!nz){
                            const uint8_t acq=uint8_t(lx_side::code_ac(side_dec,side_state,int(fi),b-lx_sfc::SFC_FIRST_BAND,0));
                            const float target_l2=lx_sfc::decode_gain32(acq)*std::sqrt(2.0f*float(k));
                            lx_sfc::anti_collapse_stereo_band(cL.data(),cR.data(),lo,hi,target_l2,uint32_t(fi),nch==1,ct,st,ms);
                            {   // v0.56 holes: noise everywhere (gain > 0) or silence
                                const bool z=!(target_l2>0.0f);
                                for(int ii=lo;ii<hi;++ii){ zh_l[size_t(ii)]=uint8_t(z||(nch==1&&ct==0.f)); zh_r[size_t(ii)]=uint8_t(z||(nch==1&&st==0.f)); } }
                        }
                    }
                    continue;
                }
                const float target_l2=sfc_active?lx_sfc::decode_gain32(sfd.gain[b-lx_sfc::SFC_FIRST_BAND])*std::sqrt(2.0f*float(k)):0.0f;
                if(sfc_active){
                    const int sj=b-lx_sfc::SFC_FIRST_BAND;
                    if(sfd.mode[sj]){
                        const int sb=b-1; const int slo=edge[sb],shi=edge[sb+1];
                        lx_sfc::fold_stereo_band(cL.data(),cR.data(),slo,shi,lo,hi,target_l2);
                    }else lx_sfc::continue_stereo_band_guided(cL.data(),cR.data(),lo,hi,target_l2,uint32_t(fi),sfd.ar_k1[sj],sfd.ar_k2[sj]);
                    if(!sfd.mode[sj]){
                        lx_sfc::apply_spectral_tilt3(cL.data(),cR.data(),lo,hi,target_l2,sfd.tilt[sj]);
                        lx_sfc::apply_sfc_diffuse_guard(cL.data(),cR.data(),lo,hi,target_l2,sfd.tilt[sj],sfc_guard_exposure[sj]);
                    }
                    if(sfd.ifc_on[sj]) lx_sfc::apply_ifc_band(cL.data(),cR.data(),lo,hi,target_l2,sfd.ifc_mode[sj],sfd.ifc_pos[sj],sfd.ifc_amp[sj]);
                }
            }
            lx_fill::state().process(cL.data(),cR.data(),k,coded,edge.data(),ERB_BANDS,nf_delta.data(),fi,zh_l.data(),zh_r.data());
            if(mono_core) std::copy(cL.begin(),cL.begin()+k,cR.begin());   // v0.57: R = L (INF filled L only)
            const bool synth=!(lx_inf::control().mode==lx_inf::ANALYSE && lx_inf::control().spectra_only);
            std::fill(cL.begin()+coded,cL.begin()+k,0.f);std::fill(cR.begin()+coded,cR.begin()+k,0.f);
            {
            bool floor_frame=floor_lvl>0.f && (!floor_long || k==K_LONG);
            if(floor_frame){ bool any=false; for(int i=0;i<int(coded) && !any;++i) any=(cL[size_t(i)]!=0.f || cR[size_t(i)]!=0.f); floor_frame=any; }   // a frame without any coefficient stays digital silence
            if(floor_frame){   // v0.51 floor fill: after INF (its symbols depend on the holes), before the TNS synthesis
                uint32_t rs=0x51ED270Bu^uint32_t(fi*2654435761u);
                const double hz=24000.0/double(k);
                const int fctx=floor_ctx;
                double be[2][ERB_BANDS];   // decoded energy of each band and channel before the fill
                for(int b=0;b<ERB_BANDS;++b){ double e0=0.0,e1=0.0; const int rlo=edge[b],rhi=std::min(int(edge[b+1]),int(coded));
                    for(int i=rlo;i<rhi;++i){ e0+=double(cL[size_t(i)])*cL[size_t(i)]; e1+=double(cR[size_t(i)])*cR[size_t(i)]; }
                    be[0][b]=e0; be[1][b]=e1; }
                for(int b=0;b<ERB_BANDS;++b){
                    const int rlo=edge[b],rhi=std::min(int(edge[b+1]),int(coded)); if(rlo>=rhi) continue;
                    if(nf_delta[size_t(b)]<=0.f || nf_code[size_t(b)]>=448) continue;   // not coded directly / silent band
                    // no fill next to digital silence in time (the band of the previous or the next frame at the coarsest
                    // steps; the next frame is only known inside the superframe): noise there would stand in the silence
                    if((fi>0 && int(scales[(size_t(fi)-1)*ERB_BANDS+size_t(b)])>=448) || (size_t(fi)+1<size_t(vh.frame_count) && int(scales[(size_t(fi)+1)*ERB_BANDS+size_t(b)])>=448)) continue;
                    if(0.5*double(rlo+rhi)*hz<floor_fmin) continue;
                    // the fill follows the decoded channel balance around the band (the band and FLOOR_CTX bands on each
                    // side): the quieter channel gets less by its share of that energy, a channel without any coefficient
                    // there none (no noise beside a hard-panned source)
                    double fe[2]={0.0,0.0};
                    for(int bb=std::max(0,b-fctx);bb<=std::min(ERB_BANDS-1,b+fctx);++bb){ fe[0]+=be[0][bb]; fe[1]+=be[1][bb]; }
                    for(int ch=0;ch<2;++ch){
                        float* c=ch?cR.data():cL.data(); float lvl=(be[ch][b]>0.0?floor_lvl:floor_empty)*nf_delta[size_t(b)];
                        lvl*=float(std::min(1.0,std::sqrt(2.0*fe[ch]/(fe[0]+fe[1]+1.0e-30)))); if(!(lvl>0.f)) continue;
                        for(int i=rlo;i<rhi;++i) if(c[i]==0.f){ rs=rs*1664525u+1013904223u; c[i]=lvl*((float(rs>>8)*(1.0f/8388608.0f))-1.0f); }
                    }
                }
            }
            {   // v0.47: TNS synthesis with the parameters decoded by lx_fill (all modes 0 when the stream has none)
                const lx_tns::P2& T=lx_tns::current();
                if(((T.mode[0]|T.mode[1]|T.mode[2]|T.mode[3])&15u)!=0 && lx_tns::lo_band()<ERB_BANDS)
                    lx_tns::synth_v2(cL.data(),cR.data(),edge,lx_tns::lo_band(),coded,T,lx_tns::order_for(k));
            }
            if(top_on){   // mirror image of the top of the coded range, level falling linearly in dB
                const int n=lx_inf::top_bin(int(k),top100)-int(coded);
                if(n>0 && int(coded)-n>=0){ const double st=-0.5*double(top_att1-top_att0)/(20.0*double(n));
                    const float rr=float(std::pow(10.0,st)); float g=float(std::pow(10.0,0.5*st-0.5*double(top_att0)/20.0));
                    for(int j=0;j<n;++j){ cL[size_t(coded+j)]=g*cL[size_t(coded-1-j)]; cR[size_t(coded+j)]=g*cR[size_t(coded-1-j)]; g*=rr; } } }
            }   // synth
            const double sfc_frame_support=double(k)/double(K_LONG);
            for(int gj=0;gj<lx_sfc::SFC_BANDS;++gj)
                sfc_diffuse_exposure[gj]=(sfd.mask&(1u<<gj))?(sfc_guard_exposure[gj]+sfc_frame_support):0.0;

            // Same synthesis order as the former final pass, but coefficients
            // are consumed immediately instead of being reread cold later.
            const bool ovl_cur_long=ovl_at(unsigned(lf));
            const int ohl=ovl_prev_long?ovl_long:lx_nsmdct::HALF_OVERLAP, ohr=ovl_cur_long?ovl_long:lx_nsmdct::HALF_OVERLAP;
            ovl_prev_long=ovl_cur_long;
            if(!synth){}
            else if(ohl!=lx_nsmdct::HALF_OVERLAP || ohr!=lx_nsmdct::HALF_OVERLAP){
                if(k!=K_LONG) throw std::runtime_error("long overlap on a short block");
                invL.d2048.inverse_overlap_add_var(cL.data(),pos,vh.total_samples_per_channel,decoded.pcm.data(),ohl,ohr,2,0);
                invR.d2048.inverse_overlap_add_var(cR.data(),pos,vh.total_samples_per_channel,decoded.pcm.data(),ohl,ohr,2,1);
            } else
            switch(k){
                case 1024: invL.d2048.inverse_overlap_add_stereo(invR.d2048,cL.data(),cR.data(),pos,vh.total_samples_per_channel,decoded.pcm.data()); break;
                case  768: invL.d1024.inverse_overlap_add_stereo(invR.d1024,cL.data(),cR.data(),pos,vh.total_samples_per_channel,decoded.pcm.data()); break;
                case  512: invL.d512 .inverse_overlap_add_stereo(invR.d512 ,cL.data(),cR.data(),pos,vh.total_samples_per_channel,decoded.pcm.data()); break;
                case  384: invL.d256 .inverse_overlap_add_stereo(invR.d256 ,cL.data(),cR.data(),pos,vh.total_samples_per_channel,decoded.pcm.data()); break;
                default: throw std::runtime_error("unsupported Fold-MDCT block size");
            }
            pos+=size_t(k);
        }
        if(!side_dec.done())throw std::runtime_error("side stream length mismatch");
        if(!tile_fed && !tile_dec.done())throw std::runtime_error("coefficient stream length mismatch");
        globalFrame+=nframes;
        // v0.64.7: samples before pos - K_LONG are final (the next frame overlaps at most half a long block back)
        if(decoded.progress) decoded.progress(globalFrame>=vh.frame_count? vh.total_samples_per_channel
            : std::min<uint64_t>(vh.total_samples_per_channel,pos>size_t(K_LONG)? uint64_t(pos-size_t(K_LONG)) : 0u));
    }
    return 0;
}
} // namespace lxvoxel
