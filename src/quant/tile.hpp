#pragma once
// LX-VOXEL coefficient coding: 4-state dependent scalar quantisation (TCQ) and the direct-coordinate tiling.
//
// Tiling: the directly coded coordinates of a frame, which the decoder knows before the coefficient stream:
//   band b, channel ch is direct  <=>
//       !(b >= HF0 && SFC(b))                      (SFC bands are reconstructed, not coded)
//    && !(ch == 1 && IS enabled && b >= istart)    (intensity bands: one channel)
//    && !(ch == 1 && mono core)                     (v0.57, header flag 0x0800: S is never coded)
//    && (edge[b] < cut(k) || escape(b))            (bands above 16.59 kHz: AC unless escaped)
// Direct bins are gathered per channel in two segments, [0,HF0) and [HF0,48), so SFC decisions never re-tile the low
// segment. Each segment of n coordinates is cut into tiles of 64 and the binary decomposition of n mod 64. Non-direct
// bins carry q = 0.
//
// Coefficients (TCQ, VVC-style dependent quantisation): Q0 (states 0,1) v = 2k, Q1 (states 2,3) v = 2k - sgn(k),
// next state = T[state][k & 1], restarting at every segment. Per tile one adaptive zero flag; per coordinate |k| unary
// with NBIN contexted bins and an Exp-Golomb-0 tail in bypass bits, sign in bypass.
//
// Binary adaptive rANS, 12-bit probabilities, byte renormalisation, two interleaved states on one byte stream.
#include <array>
#include <cstdint>
#include <cstring>
#include <vector>
#include <memory>
#include <limits>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#if defined(__SSE4_1__)
#include <immintrin.h>
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#endif

namespace lx_tcq {

// ---------------------------------------------------------------- rANS
namespace detail {
constexpr uint32_t PREC=12, TOT=1u<<PREC, RL=1u<<23;
}

struct Event { uint16_t start, freq; };   // cumulative start and frequency, both in units of 2^-12

namespace detail {
// Exact division by f in [1, TOT) for the renormalised state x < 2^31:
//   m_f = floor(2^62 / f) + 1  =>  floor(x m_f / 2^62) = floor(x / f),
// because the excess x (m_f - 2^62/f) / 2^62 < 2^-31 < 1/f  and  frac(x/f) <= 1 - 1/f.
struct Recip { std::array<uint64_t,TOT> m{}; Recip(){ for(uint32_t f=1;f<TOT;++f) m[f]=(uint64_t(1)<<62)/f+1u; } };
inline const Recip& recip(){ static const Recip r; return r; }
static inline uint32_t div_exact(uint32_t x,uint64_t m){
#if defined(_MSC_VER) && !defined(__clang__)
    uint64_t hi; const uint64_t lo=_umul128(uint64_t(x),m,&hi); return uint32_t((hi<<2)|(lo>>62));
#else
    return uint32_t((unsigned __int128)x*m>>62);
#endif
}
}

// Two interleaved rANS states (event i uses state i & 1) over one byte stream:
// the two arithmetic chains are independent, which halves the serial latency of
// both finish() and the decoder.  Bytes are produced back-to-front, so the
// decoder reads them front-to-back in exactly reversed order.
class Encoder {
    std::vector<Event> buf; size_t n=0;
public:
    // Worst case per coefficient: NBIN unary bins + 63 EG0 bits + sign = 70 events.
    static constexpr size_t EVENTS_PER_COEF=72;
    void clear(){ n=0; }
    size_t size() const { return n; }
    // Called once per tile (and once per frame for side flags): afterwards
    // put/bypass are plain stores.  Capacity grows geometrically and persists.
    void reserve(size_t k){ if(buf.size()<n+k) buf.resize(std::max(2*buf.size(),n+k)); }
    void put(uint16_t p0,unsigned bit){ buf[n++]={uint16_t(bit*p0),uint16_t(bit?detail::TOT-p0:p0)}; }
    void bypass(unsigned bit){ buf[n++]={uint16_t(bit*(detail::TOT/2)),uint16_t(detail::TOT/2)}; }
    void bypass_bits(uint32_t v,unsigned k){ for(unsigned i=k;i>0;--i) bypass((v>>(i-1))&1u); }
    // Renormalisation emits at most two bytes per event (x < 2^31, xmax = 2^19 f >= 2^19).
    std::vector<uint8_t> finish() const {
        using namespace detail;
        const std::unique_ptr<uint8_t[]> out(new uint8_t[2*n+16]);   // uninitialised: every returned byte is written
        uint8_t* const end=out.get()+2*n+16; uint8_t* p=end;
        uint32_t x[2]={RL,RL}; const Recip& R=recip();
        for(size_t i=n;i>0;){
            --i; uint32_t& s=x[i&1u];
            const Event e=buf[i];
            const uint32_t f=e.freq, c=e.start;
            const uint32_t xmax=((RL>>PREC)<<8)*f;
            while(s>=xmax){ *--p=uint8_t(s); s>>=8; }
            const uint32_t q=div_exact(s,R.m[f]);
            s=(q<<PREC)+(s-q*f)+c;
        }
        for(int l=1;l>=0;--l){ uint32_t s=x[l]; for(int j=0;j<4;++j){ *--p=uint8_t(s); s>>=8; } }
        return std::vector<uint8_t>(p,end);
    }
};

class Decoder {
    const uint8_t* p=nullptr; size_t n=0, pos=0; uint32_t x[2]={0,0}; unsigned lane=0;
    void renorm(uint32_t& s){ while(s<detail::RL){ if(pos>=n) throw std::runtime_error("TCQ coder underflow"); s=(s<<8)|p[pos++]; } }
public:
    Decoder()=default;
    Decoder(const uint8_t* d,size_t sz){ init(d,sz); }
    void init(const uint8_t* d,size_t sz){
        p=d;n=sz;pos=0;lane=0;
        if(n<8) throw std::runtime_error("short TCQ coder stream");
        for(int l=0;l<2;++l){ uint32_t s=0; for(int j=0;j<4;++j) s=(s<<8)|p[pos++]; x[l]=s; }
    }
    unsigned get(uint16_t p0){
        using namespace detail;
        uint32_t& s=x[lane]; lane^=1u;
        const uint32_t r=s&(TOT-1);
        const unsigned bit=r>=p0;
        const uint32_t f=bit?(TOT-p0):p0, c=bit?p0:0u;
        s=f*(s>>PREC)+r-c; renorm(s);
        return bit;
    }
    unsigned bypass(){ return get(uint16_t(detail::TOT/2)); }
    uint32_t bypass_bits(unsigned k){ uint32_t v=0; for(unsigned i=0;i<k;++i) v=(v<<1)|bypass(); return v; }
    bool done() const { return pos==n && x[0]==detail::RL && x[1]==detail::RL; }
    size_t consumed() const { return pos; }
};

// ---------------------------------------------------------------- adaptive bit
// Two-rate probability estimate (fast 1/16, slow 1/128), 16-bit states.
struct Bit {
    uint16_t a=32768, b=32768;
    // The update keeps a in [15, 65520] and b in [127, 65408] for every bit sequence
    // starting at 32768 (a fixed point of x -/+ x>>r is reached before the bounds), so
    // (a+b)>>5 lies in [4, 4095]: a valid 12-bit probability without clamping.
    uint16_t p0() const { return uint16_t((uint32_t(a)+uint32_t(b))>>5); }
    // Branch on the coded bit (not a signal value): measured ~4 % faster than the masked form.
    void update(unsigned bit){
        if(bit){ a-=a>>4; b-=b>>7; } else { a+=(65535u-a)>>4; b+=(65535u-b)>>7; }
    }
};

// ---------------------------------------------------------------- context model
// Coefficient classes: 0 = quantiser Q0 (states 0,1), 1 = quantiser Q1 (states 2,3).
struct Model {
    static constexpr int NCLS=2;
    static constexpr int NNB=6;     // neighbourhood magnitude bucket
    static constexpr int NT=4;      // temporal state: n/a, 0, small, large
    static constexpr int NG=6;      // band group
    static constexpr int NBIN=6;    // contexted unary bins
    std::array<Bit,NCLS*NNB*NT*NG*NBIN> bins{};
    std::array<Bit,7*NT*NG*2> zero_block{};   // per (m, temporal, band group, ch)
    std::array<Bit,64> esc{};                  // escape flags (cut-band direct escapes)
};

static inline int nb_bucket(int s){ if(s<=0) return 0; const int b=1+(31-__builtin_clz(unsigned(s))); return b<Model::NNB-1?b:Model::NNB-1; }

// Exp-Golomb order 0 in bypass bits for unary overflow.
static inline void put_eg0(Encoder& e,uint32_t u){
    const uint32_t v=u+1u; const unsigned k=31u-unsigned(__builtin_clz(v));
    for(unsigned i=0;i<k;++i) e.bypass(0); e.bypass(1);
    e.bypass_bits(v&((1u<<k)-1u),k);
}
static inline uint32_t get_eg0(Decoder& d){
    unsigned k=0; while(!d.bypass()){ if(++k>30) throw std::runtime_error("TCQ coder EG overflow"); }
    const uint32_t low=d.bypass_bits(k); return ((1u<<k)|low)-1u;
}

// Unary with contexted first NBIN bins, then EG0 tail.
static inline void put_unary(Encoder& e,Bit* ctx,uint32_t t){
    for(int j=0;j<Model::NBIN;++j){
        const unsigned stop=(t==uint32_t(j));
        e.put(ctx[j].p0(),stop?0u:1u); ctx[j].update(stop?0u:1u);
        if(stop) return;
    }
    put_eg0(e,t-uint32_t(Model::NBIN));
}
static inline uint32_t get_unary(Decoder& d,Bit* ctx){
    for(int j=0;j<Model::NBIN;++j){
        const unsigned bit=d.get(ctx[j].p0()); ctx[j].update(bit);
        if(!bit) return uint32_t(j);
    }
    return uint32_t(Model::NBIN)+get_eg0(d);
}

static inline Bit* coord_ctx(Model& md,int cls,int s,int t,int g){
    return &md.bins[size_t((((cls*Model::NNB+nb_bucket(s))*Model::NT+t)*Model::NG+g)*Model::NBIN)];
}
static inline Bit& zero_ctx(Model& md,int m,int t,int g,int ch){
    return md.zero_block[size_t(((m*Model::NT+t)*Model::NG+g)*2+ch)];
}

// ---------------------------------------------------------------- dependent quantisation tables
// Q0 (states 0,1): v = 2k;  Q1 (states 2,3): v = 2k - sgn(k);  next = T[state][k & 1].
constexpr uint8_t TCQ_NEXT[4][2]={{0,2},{2,0},{1,3},{3,1}};
static inline int32_t tcq_index(int32_t v,int st){ return st<2 ? v/2 : (v+(v>0)-(v<0))/2; }
static inline int32_t tcq_value(int32_t k,int st){ return st<2 ? 2*k : 2*k-(k>0)+(k<0); }

// ---------------------------------------------------------------- rate model
// Exact code length (bits) of a vector under the *current* adaptive model,
// without updating it: the encoder's rate term for D + lambda*R decisions.
struct Log2Tab { std::array<float,4096> c0{},c1{}; Log2Tab(){ for(int p=1;p<4096;++p){ c0[size_t(p)]=-float(std::log2(double(p)/4096.0)); c1[size_t(p)]=-float(std::log2(1.0-double(p)/4096.0)); } } };
inline const Log2Tab& log2tab(){ static const Log2Tab t; return t; }
static inline float bitcost(const Bit& b,unsigned bit){ const auto& T=log2tab(); const uint16_t p=b.p0(); return bit?T.c1[p]:T.c0[p]; }
static inline float unary_cost(const Bit* ctx,uint32_t t){
    float c=0.f;
    for(int j=0;j<Model::NBIN;++j){ if(t==uint32_t(j)) return c+bitcost(ctx[j],0); c+=bitcost(ctx[j],1); }
    const uint32_t v=t-uint32_t(Model::NBIN)+1u; const unsigned k=31u-unsigned(__builtin_clz(v));
    return c+float(2*k+1);
}
// Entropy-constrained dependent quantisation (ECTCQ / VVC-DQ): Viterbi over the
// 4-state trellis minimising  e^2 + lambda * R,  R = exact code length of |k| under
// the current adaptive model (survivor-path neighbourhood) + 1 sign bit.
// pos[i] = index of coordinate i inside its coding tile (neighbourhood resets).
// lambda: the trellis selects among all points of the union grid Z (step 1), so the
// marginal trade-off is the high-rate slope of that grid: dD/dR = -2 ln2 * 1/12.
constexpr float TCQ_LAMBDA=float(0.6931471805599453/6.0);
constexpr int TCQ_MAXN=1024;
// Exact slope -dD/dH / step^2 for a symmetric Laplace density and a
// nearest-neighbour unit scalar grid. TCQ uses the union grid, so this is
// a rate-model approximation, not the exact dependent-quantizer slope.
inline float tcq_laplace_slope(float meanabs){
    if(!(meanabs>0.f)) return 0.f;
    const double x=0.5/double(meanabs);
    // Avoid cancellation of the O(x^3) numerator near the high-rate limit.
    if(x<0.0001) return TCQ_LAMBDA;
    const double a=std::exp(-x), q=a*a, v=-std::expm1(-2*x);
    const double dh=std::log(2.0)+x-std::log1p(a)+2*x*q*(1/v+2/(v*v));
    const double num=x*(1+q)-v;
    return float(std::log(2.0)*num/(x*x*v*v*dh));
}
// Code-length table of the current model, built once per frame (the model only
// changes when a frame is entropy coded).  Row = (Q0|Q1, neighbourhood, temporal,
// group); entry a<NB = unary(a) + sign bit, entry NB = all-continue prefix + sign
// (the EG0 tail is added per value).
constexpr int TCQ_ROWS=2*Model::NNB*Model::NT*Model::NG, TCQ_W=Model::NBIN+1, TCQ_TAB=TCQ_ROWS*TCQ_W;
inline void tcq_rate_table(const Model& md,float* tab){
    constexpr int NB=Model::NBIN;
    for(int q=0;q<2;++q) for(int nb=0;nb<Model::NNB;++nb) for(int t=0;t<Model::NT;++t) for(int g=0;g<Model::NG;++g){
        const Bit* ctx=&md.bins[size_t((((q*Model::NNB+nb)*Model::NT+t)*Model::NG+g)*NB)];
        float* r=tab+(((q*Model::NNB+nb)*Model::NT+t)*Model::NG+g)*TCQ_W; float cum=0.f;
        for(int j=0;j<NB;++j){ r[j]=cum+bitcost(ctx[j],0)+float(j!=0); cum+=bitcost(ctx[j],1); }
        r[NB]=cum+1.f;
    }
}

// Optional per-coefficient term eta_i: J = (u-v)^2 + lambda*price*R - eta_i*v^2 (nullptr = none). The encoder sets
// it only for bands that must decode to zero (v0.48 fix, eta = -1e9: every non-zero candidate is prohibitive).
inline thread_local const float* g_tcq_eta=nullptr;

// Forward-pass trace of one Viterbi run: survivor values/back-pointers and the
// trellis state *before* each coefficient.  A later run whose inputs agree on the
// prefix [0, start) resumes at `start` with identical results (the forward
// recursion depends only on the prefix).
struct TcqTrace {
    alignas(16) int32_t val[TCQ_MAXN][4], from[TCQ_MAXN][4];
    alignas(16) float cost[TCQ_MAXN+1][4];
    alignas(16) int32_t a1[TCQ_MAXN+1][4], a2[TCQ_MAXN+1][4];
};

#if defined(__SSE4_1__)
// 4-lane Viterbi: lane = trellis state.  Per coefficient: candidates of Q0 (lanes 0,1)
// and Q1 (lanes 2,3), branch-free selection, and the fixed butterfly
//   ns0 <- (0,even)|(1,odd)  ns1 <- (2,even)|(3,odd)  ns2 <- (0,odd)|(1,even)  ns3 <- (2,odd)|(3,even)
// realised as two shuffles + one compare/blend.
static inline __m128i tcq_floor_log2(__m128i x){           // x >= 0; returns -127 for x = 0
    return _mm_sub_epi32(_mm_srli_epi32(_mm_castps_si128(_mm_cvtepi32_ps(x)),23),_mm_set1_epi32(127));
}
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0){
    constexpr int NB=Model::NBIN, NTG=Model::NT*Model::NG;
    auto& val=tr.val; auto& from=tr.from;
    const __m128 INF=_mm_set1_ps(std::numeric_limits<float>::infinity());
    __m128 cost=_mm_blend_ps(INF,_mm_setzero_ps(),1);
    __m128i a1=_mm_setzero_si128(), a2=_mm_setzero_si128();
    if(start>0){ cost=_mm_load_ps(tr.cost[start]); a1=_mm_load_si128((const __m128i*)tr.a1[start]); a2=_mm_load_si128((const __m128i*)tr.a2[start]); }
    const __m128i qmask=_mm_setr_epi32(0,0,-1,-1), qrow=_mm_setr_epi32(0,0,Model::NNB*NTG,Model::NNB*NTG);
    const __m128i one=_mm_set1_epi32(1), zero=_mm_setzero_si128(), vNB=_mm_set1_epi32(NB);
    const __m128i srcA=_mm_setr_epi32(0,2,0,2), srcB=_mm_setr_epi32(1,3,1,3);
    const __m128 vlam=_mm_set1_ps(lam);
    for(int i=start;i<n;++i){
        _mm_store_ps(tr.cost[i],cost); _mm_store_si128((__m128i*)tr.a1[i],a1); _mm_store_si128((__m128i*)tr.a2[i],a2);
        const float u=y[i], su=std::copysign(1.f,u);
        const int32_t kb0=int32_t(std::floor(u*0.5f)), kb1=int32_t(std::floor((u+su)*0.5f));
        const __m128i kb=_mm_setr_epi32(kb0,kb0,kb1,kb1);
        const __m128i odd=_mm_and_si128(kb,one);
        const __m128i ke=_mm_add_epi32(kb,odd), ko=_mm_sub_epi32(_mm_add_epi32(kb,one),odd);
        const auto value=[&](__m128i k){ const __m128i sg=_mm_sub_epi32(_mm_cmplt_epi32(k,zero),_mm_cmpgt_epi32(k,zero));
                                         return _mm_sub_epi32(_mm_slli_epi32(k,1),_mm_and_si128(sg,qmask)); };
        const __m128i ve=value(ke), vo=value(ko);
        const __m128 vu=_mm_set1_ps(u);
        const __m128 de=_mm_sub_ps(vu,_mm_cvtepi32_ps(ve)), dq=_mm_sub_ps(vu,_mm_cvtepi32_ps(vo));
        // neighbourhood bucket of the survivor path: clamp(1 + floor(log2 s), 0, NNB-1)
        const __m128i sN=_mm_add_epi32(_mm_and_si128(a1,_mm_set1_epi32(-int(pos[i]>0))),_mm_and_si128(a2,_mm_set1_epi32(-int(pos[i]>1))));
        const __m128i nb=_mm_min_epi32(_mm_max_epi32(_mm_add_epi32(tcq_floor_log2(sN),one),zero),_mm_set1_epi32(Model::NNB-1));
        const __m128i row=_mm_mullo_epi32(_mm_add_epi32(_mm_add_epi32(qrow,_mm_mullo_epi32(nb,_mm_set1_epi32(NTG))),_mm_set1_epi32(int(tmp[i])*Model::NG+int(grp[i]))),_mm_set1_epi32(TCQ_W));
        const auto rate=[&](__m128i k)->__m128{
            const __m128i a=_mm_abs_epi32(k);
            const __m128i idx=_mm_add_epi32(row,_mm_min_epi32(a,vNB));
            const __m128i tl=_mm_sub_epi32(_mm_max_epi32(a,vNB),_mm_set1_epi32(NB-1));
            const __m128 tail=_mm_and_ps(_mm_castsi128_ps(_mm_cmpgt_epi32(a,_mm_set1_epi32(NB-1))),
                                         _mm_cvtepi32_ps(_mm_add_epi32(_mm_slli_epi32(tcq_floor_log2(tl),1),one)));
#if defined(__AVX2__)
            const __m128 r=_mm_i32gather_ps(tab,idx,4);
#else
            alignas(16) int32_t ix[4]; _mm_store_si128((__m128i*)ix,idx);
            const __m128 r=_mm_setr_ps(tab[ix[0]],tab[ix[1]],tab[ix[2]],tab[ix[3]]);
#endif
            return _mm_add_ps(r,tail);
        };
#if defined(__AVX2__)
        const __m128 r0=_mm_i32gather_ps(tab,row,4);
#else
        alignas(16) int32_t rx[4]; _mm_store_si128((__m128i*)rx,row);
        const __m128 r0=_mm_setr_ps(tab[rx[0]],tab[rx[1]],tab[rx[2]],tab[rx[3]]);
#endif
        // J = lambda R + e^2 as one explicit fused op where FMA exists, independent of the
        // compiler's contraction policy.
#if defined(__FMA__)
        const __m128 je=_mm_fmadd_ps(vlam,rate(ke),_mm_mul_ps(de,de));
        const __m128 jz=_mm_fmadd_ps(vlam,r0,_mm_mul_ps(vu,vu));
        const __m128 jo=_mm_fmadd_ps(vlam,rate(ko),_mm_mul_ps(dq,dq));
#else
        const __m128 je=_mm_add_ps(_mm_mul_ps(de,de),_mm_mul_ps(vlam,rate(ke)));
        const __m128 jz=_mm_add_ps(_mm_mul_ps(vu,vu),_mm_mul_ps(vlam,r0));
        const __m128 jo=_mm_add_ps(_mm_mul_ps(dq,dq),_mm_mul_ps(vlam,rate(ko)));
#endif
        const __m128 z=_mm_cmplt_ps(jz,je);
        const __m128 JE=_mm_add_ps(cost,_mm_blendv_ps(je,jz,z));
        const __m128i VE=_mm_andnot_si128(_mm_castps_si128(z),ve);
        const __m128 JO=_mm_add_ps(cost,jo);
        const __m128 A=_mm_shuffle_ps(JE,JO,_MM_SHUFFLE(2,0,2,0)), B=_mm_shuffle_ps(JO,JE,_MM_SHUFFLE(3,1,3,1));
        const __m128i VA=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(VE),_mm_castsi128_ps(vo),_MM_SHUFFLE(2,0,2,0)));
        const __m128i VB=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(vo),_mm_castsi128_ps(VE),_MM_SHUFFLE(3,1,3,1)));
        const __m128i A1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(2,0,2,0)), B1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(3,1,3,1));
        const __m128 w=_mm_cmplt_ps(B,A); const __m128i wi=_mm_castps_si128(w);
        cost=_mm_blendv_ps(A,B,w);
        const __m128i v=_mm_blendv_epi8(VA,VB,wi);
        _mm_store_si128((__m128i*)val[i],v);
        _mm_store_si128((__m128i*)from[i],_mm_blendv_epi8(srcA,srcB,wi));
        a2=_mm_blendv_epi8(A1,B1,wi); a1=_mm_abs_epi32(v);
    }
    _mm_store_ps(tr.cost[n],cost); _mm_store_si128((__m128i*)tr.a1[n],a1); _mm_store_si128((__m128i*)tr.a2[n],a2);
    alignas(16) float c[4]; _mm_store_ps(c,cost);
    int st=0; for(int s2=1;s2<4;++s2) st=c[s2]<c[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#else
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0){
    constexpr float INF=std::numeric_limits<float>::infinity();
    constexpr int NB=Model::NBIN;
    const auto rate=[&](const float* r,uint32_t a)->float{
        const uint32_t t=std::max(a,uint32_t(NB))-uint32_t(NB-1);
        return r[std::min(a,uint32_t(NB))]+float(a>=uint32_t(NB))*float(2*(31-__builtin_clz(t))+1);
    };
    constexpr uint8_t PRED[4][2][2]={{{0,0},{1,1}},{{2,0},{3,1}},{{0,1},{1,0}},{{2,1},{3,0}}};
    float cost[4]={0.f,INF,INF,INF}; int32_t a1[4]={},a2[4]={};
    auto& val=tr.val; auto& from=tr.from;
    if(start>0) for(int s2=0;s2<4;++s2){ cost[s2]=tr.cost[start][s2]; a1[s2]=tr.a1[start][s2]; a2[s2]=tr.a2[start][s2]; }
    for(int i=start;i<n;++i){
        for(int s2=0;s2<4;++s2){ tr.cost[i][s2]=cost[s2]; tr.a1[i][s2]=a1[s2]; tr.a2[i][s2]=a2[s2]; }
        const float u=y[i], su=std::copysign(1.f,u);
        float ce[2][3]; int32_t cv[2][3]; uint32_t ca[2][3];
        for(int q=0;q<2;++q){
            const int32_t kb=int32_t(std::floor((u+float(q)*su)*0.5f));
            const int32_t odd=kb&1, ks[3]={kb+odd,0,kb+1-odd};
            for(int c=0;c<3;++c){ const int32_t v=tcq_value(ks[c],2*q); const float e=u-float(v);
                ce[q][c]=e*e; cv[q][c]=v; ca[q][c]=uint32_t(std::abs(ks[c])); }
        }
        const int rb=int(tmp[i])*Model::NG+int(grp[i]);
        float bj[4][2]; int32_t bv[4][2];
        for(int st=0;st<4;++st){
            const int q=st>>1;
            const int sN=(pos[i]>0)*a1[st]+(pos[i]>1)*a2[st];
            const float* r=tab+((q*Model::NNB+nb_bucket(sN))*Model::NT*Model::NG+rb)*TCQ_W;
            const float je=ce[q][0]+lam*rate(r,ca[q][0]), jz=ce[q][1]+lam*r[0], jo=ce[q][2]+lam*rate(r,ca[q][2]);
            const bool z=jz<je;
            bj[st][0]=cost[st]+(z?jz:je); bv[st][0]=z?0:cv[q][0];
            bj[st][1]=cost[st]+jo;        bv[st][1]=cv[q][2];
        }
        float nc[4]; int32_t n1[4],n2[4];
        for(int ns=0;ns<4;++ns){
            const int s0=PRED[ns][0][0],p0=PRED[ns][0][1],s1=PRED[ns][1][0],p1=PRED[ns][1][1];
            const bool w=bj[s1][p1]<bj[s0][p0];
            const int sf=w?s1:s0, pf=w?p1:p0;
            nc[ns]=bj[sf][pf]; val[i][ns]=bv[sf][pf]; from[i][ns]=sf;
            n1[ns]=std::abs(bv[sf][pf]); n2[ns]=a1[sf];
        }
        for(int s2=0;s2<4;++s2){ cost[s2]=nc[s2]; a1[s2]=n1[s2]; a2[s2]=n2[s2]; }
    }
    for(int s2=0;s2<4;++s2){ tr.cost[n][s2]=cost[s2]; tr.a1[n][s2]=a1[s2]; tr.a2[n][s2]=a2[s2]; }
    int st=0; for(int s2=1;s2<4;++s2) st=cost[s2]<cost[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#endif

#if defined(__SSE4_1__)
// 4-lane Viterbi: lane = trellis state.  Per coefficient: candidates of Q0 (lanes 0,1)
// and Q1 (lanes 2,3), branch-free selection, and the fixed butterfly
//   ns0 <- (0,even)|(1,odd)  ns1 <- (2,even)|(3,odd)  ns2 <- (0,odd)|(1,even)  ns3 <- (2,odd)|(3,even)
// realised as two shuffles + one compare/blend.
inline void tcq_quantize_price(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start,const float* price){
    const float* const g_tcq_eta=lx_tcq::g_tcq_eta;   // v0.55: read the thread_local once (emutls call per access)
    constexpr int NB=Model::NBIN, NTG=Model::NT*Model::NG;
    auto& val=tr.val; auto& from=tr.from;
    const __m128 INF=_mm_set1_ps(std::numeric_limits<float>::infinity());
    __m128 cost=_mm_blend_ps(INF,_mm_setzero_ps(),1);
    __m128i a1=_mm_setzero_si128(), a2=_mm_setzero_si128();
    if(start>0){ cost=_mm_load_ps(tr.cost[start]); a1=_mm_load_si128((const __m128i*)tr.a1[start]); a2=_mm_load_si128((const __m128i*)tr.a2[start]); }
    const __m128i qmask=_mm_setr_epi32(0,0,-1,-1), qrow=_mm_setr_epi32(0,0,Model::NNB*NTG,Model::NNB*NTG);
    const __m128i one=_mm_set1_epi32(1), zero=_mm_setzero_si128(), vNB=_mm_set1_epi32(NB);
    const __m128i srcA=_mm_setr_epi32(0,2,0,2), srcB=_mm_setr_epi32(1,3,1,3);
    for(int i=start;i<n;++i){
        _mm_store_ps(tr.cost[i],cost); _mm_store_si128((__m128i*)tr.a1[i],a1); _mm_store_si128((__m128i*)tr.a2[i],a2);
        const float u=y[i], su=std::copysign(1.f,u);
        const int32_t kb0=int32_t(std::floor(u*0.5f)), kb1=int32_t(std::floor((u+su)*0.5f));
        const __m128i kb=_mm_setr_epi32(kb0,kb0,kb1,kb1);
        const __m128i odd=_mm_and_si128(kb,one);
        const __m128i ke=_mm_add_epi32(kb,odd), ko=_mm_sub_epi32(_mm_add_epi32(kb,one),odd);
        const auto value=[&](__m128i k){ const __m128i sg=_mm_sub_epi32(_mm_cmplt_epi32(k,zero),_mm_cmpgt_epi32(k,zero));
                                         return _mm_sub_epi32(_mm_slli_epi32(k,1),_mm_and_si128(sg,qmask)); };
        const __m128i ve=value(ke), vo=value(ko);
        const __m128 vu=_mm_set1_ps(u);
        const __m128 de=_mm_sub_ps(vu,_mm_cvtepi32_ps(ve)), dq=_mm_sub_ps(vu,_mm_cvtepi32_ps(vo));
        // neighbourhood bucket of the survivor path: clamp(1 + floor(log2 s), 0, NNB-1)
        const __m128i sN=_mm_add_epi32(_mm_and_si128(a1,_mm_set1_epi32(-int(pos[i]>0))),_mm_and_si128(a2,_mm_set1_epi32(-int(pos[i]>1))));
        const __m128i nb=_mm_min_epi32(_mm_max_epi32(_mm_add_epi32(tcq_floor_log2(sN),one),zero),_mm_set1_epi32(Model::NNB-1));
        const __m128i row=_mm_mullo_epi32(_mm_add_epi32(_mm_add_epi32(qrow,_mm_mullo_epi32(nb,_mm_set1_epi32(NTG))),_mm_set1_epi32(int(tmp[i])*Model::NG+int(grp[i]))),_mm_set1_epi32(TCQ_W));
        const auto rate=[&](__m128i k)->__m128{
            const __m128i a=_mm_abs_epi32(k);
            const __m128i idx=_mm_add_epi32(row,_mm_min_epi32(a,vNB));
            const __m128i tl=_mm_sub_epi32(_mm_max_epi32(a,vNB),_mm_set1_epi32(NB-1));
            const __m128 tail=_mm_and_ps(_mm_castsi128_ps(_mm_cmpgt_epi32(a,_mm_set1_epi32(NB-1))),
                                         _mm_cvtepi32_ps(_mm_add_epi32(_mm_slli_epi32(tcq_floor_log2(tl),1),one)));
#if defined(__AVX2__)
            const __m128 r=_mm_i32gather_ps(tab,idx,4);
#else
            alignas(16) int32_t ix[4]; _mm_store_si128((__m128i*)ix,idx);
            const __m128 r=_mm_setr_ps(tab[ix[0]],tab[ix[1]],tab[ix[2]],tab[ix[3]]);
#endif
            return _mm_add_ps(r,tail);
        };
#if defined(__AVX2__)
        const __m128 r0=_mm_i32gather_ps(tab,row,4);
#else
        alignas(16) int32_t rx[4]; _mm_store_si128((__m128i*)rx,row);
        const __m128 r0=_mm_setr_ps(tab[rx[0]],tab[rx[1]],tab[rx[2]],tab[rx[3]]);
#endif
        const __m128 vlam=_mm_set1_ps(lam*price[i]);
        // J = lambda R + e^2 as one explicit fused op where FMA exists, independent of the
        // compiler's contraction policy.
#if defined(__FMA__)
        __m128 je=_mm_fmadd_ps(vlam,rate(ke),_mm_mul_ps(de,de));
        __m128 jz=_mm_fmadd_ps(vlam,r0,_mm_mul_ps(vu,vu));
        __m128 jo=_mm_fmadd_ps(vlam,rate(ko),_mm_mul_ps(dq,dq));
#else
        __m128 je=_mm_add_ps(_mm_mul_ps(de,de),_mm_mul_ps(vlam,rate(ke)));
        __m128 jz=_mm_add_ps(_mm_mul_ps(vu,vu),_mm_mul_ps(vlam,r0));
        __m128 jo=_mm_add_ps(_mm_mul_ps(dq,dq),_mm_mul_ps(vlam,rate(ko)));
#endif
        if(g_tcq_eta){ const __m128 et=_mm_set1_ps(g_tcq_eta[i]); const __m128 fe=_mm_cvtepi32_ps(ve), fo=_mm_cvtepi32_ps(vo);
            je=_mm_sub_ps(je,_mm_mul_ps(et,_mm_mul_ps(fe,fe))); jo=_mm_sub_ps(jo,_mm_mul_ps(et,_mm_mul_ps(fo,fo))); }
        const __m128 z=_mm_cmplt_ps(jz,je);
        const __m128 JE=_mm_add_ps(cost,_mm_blendv_ps(je,jz,z));
        const __m128i VE=_mm_andnot_si128(_mm_castps_si128(z),ve);
        const __m128 JO=_mm_add_ps(cost,jo);
        const __m128 A=_mm_shuffle_ps(JE,JO,_MM_SHUFFLE(2,0,2,0)), B=_mm_shuffle_ps(JO,JE,_MM_SHUFFLE(3,1,3,1));
        const __m128i VA=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(VE),_mm_castsi128_ps(vo),_MM_SHUFFLE(2,0,2,0)));
        const __m128i VB=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(vo),_mm_castsi128_ps(VE),_MM_SHUFFLE(3,1,3,1)));
        const __m128i A1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(2,0,2,0)), B1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(3,1,3,1));
        const __m128 w=_mm_cmplt_ps(B,A); const __m128i wi=_mm_castps_si128(w);
        cost=_mm_blendv_ps(A,B,w);
        const __m128i v=_mm_blendv_epi8(VA,VB,wi);
        _mm_store_si128((__m128i*)val[i],v);
        _mm_store_si128((__m128i*)from[i],_mm_blendv_epi8(srcA,srcB,wi));
        a2=_mm_blendv_epi8(A1,B1,wi); a1=_mm_abs_epi32(v);
    }
    _mm_store_ps(tr.cost[n],cost); _mm_store_si128((__m128i*)tr.a1[n],a1); _mm_store_si128((__m128i*)tr.a2[n],a2);
    alignas(16) float c[4]; _mm_store_ps(c,cost);
    int st=0; for(int s2=1;s2<4;++s2) st=c[s2]<c[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#else
inline void tcq_quantize_price(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start,const float* price){
    const float* const g_tcq_eta=lx_tcq::g_tcq_eta;   // v0.55: read the thread_local once (emutls call per access)
    constexpr float INF=std::numeric_limits<float>::infinity();
    constexpr int NB=Model::NBIN;
    const auto rate=[&](const float* r,uint32_t a)->float{
        const uint32_t t=std::max(a,uint32_t(NB))-uint32_t(NB-1);
        return r[std::min(a,uint32_t(NB))]+float(a>=uint32_t(NB))*float(2*(31-__builtin_clz(t))+1);
    };
    constexpr uint8_t PRED[4][2][2]={{{0,0},{1,1}},{{2,0},{3,1}},{{0,1},{1,0}},{{2,1},{3,0}}};
    float cost[4]={0.f,INF,INF,INF}; int32_t a1[4]={},a2[4]={};
    auto& val=tr.val; auto& from=tr.from;
    if(start>0) for(int s2=0;s2<4;++s2){ cost[s2]=tr.cost[start][s2]; a1[s2]=tr.a1[start][s2]; a2[s2]=tr.a2[start][s2]; }
    for(int i=start;i<n;++i){
        for(int s2=0;s2<4;++s2){ tr.cost[i][s2]=cost[s2]; tr.a1[i][s2]=a1[s2]; tr.a2[i][s2]=a2[s2]; }
        const float u=y[i], su=std::copysign(1.f,u);
        float ce[2][3]; int32_t cv[2][3]; uint32_t ca[2][3];
        for(int q=0;q<2;++q){
            const int32_t kb=int32_t(std::floor((u+float(q)*su)*0.5f));
            const int32_t odd=kb&1, ks[3]={kb+odd,0,kb+1-odd};
            for(int c=0;c<3;++c){ const int32_t v=tcq_value(ks[c],2*q); const float e=u-float(v);
                ce[q][c]=e*e; cv[q][c]=v; ca[q][c]=uint32_t(std::abs(ks[c])); }
        }
        const int rb=int(tmp[i])*Model::NG+int(grp[i]);
        float bj[4][2]; int32_t bv[4][2];
        for(int st=0;st<4;++st){
            const int q=st>>1;
            const int sN=(pos[i]>0)*a1[st]+(pos[i]>1)*a2[st];
            const float* r=tab+((q*Model::NNB+nb_bucket(sN))*Model::NT*Model::NG+rb)*TCQ_W;
            const float lp=lam*price[i];
            float je=ce[q][0]+lp*rate(r,ca[q][0]), jz=ce[q][1]+lp*r[0], jo=ce[q][2]+lp*rate(r,ca[q][2]);
            if(g_tcq_eta){ const float et=g_tcq_eta[i]; je-=et*float(cv[q][0])*float(cv[q][0]); jo-=et*float(cv[q][2])*float(cv[q][2]); }
            const bool z=jz<je;
            bj[st][0]=cost[st]+(z?jz:je); bv[st][0]=z?0:cv[q][0];
            bj[st][1]=cost[st]+jo;        bv[st][1]=cv[q][2];
        }
        float nc[4]; int32_t n1[4],n2[4];
        for(int ns=0;ns<4;++ns){
            const int s0=PRED[ns][0][0],p0=PRED[ns][0][1],s1=PRED[ns][1][0],p1=PRED[ns][1][1];
            const bool w=bj[s1][p1]<bj[s0][p0];
            const int sf=w?s1:s0, pf=w?p1:p0;
            nc[ns]=bj[sf][pf]; val[i][ns]=bv[sf][pf]; from[i][ns]=sf;
            n1[ns]=std::abs(bv[sf][pf]); n2[ns]=a1[sf];
        }
        for(int s2=0;s2<4;++s2){ cost[s2]=nc[s2]; a1[s2]=n1[s2]; a2[s2]=n2[s2]; }
    }
    for(int s2=0;s2<4;++s2){ tr.cost[n][s2]=cost[s2]; tr.a1[n][s2]=a1[s2]; tr.a2[n][s2]=a2[s2]; }
    int st=0; for(int s2=1;s2<4;++s2) st=cost[s2]<cost[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#endif

#if defined(__SSE4_1__)
// 4-lane Viterbi: lane = trellis state.  Per coefficient: candidates of Q0 (lanes 0,1)
// and Q1 (lanes 2,3), branch-free selection, and the fixed butterfly
//   ns0 <- (0,even)|(1,odd)  ns1 <- (2,even)|(3,odd)  ns2 <- (0,odd)|(1,even)  ns3 <- (2,odd)|(3,even)
// realised as two shuffles + one compare/blend.
inline void tcq_quantize_fear(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0,const float* weights=nullptr,const float* missing=nullptr,const float* price=nullptr){
    constexpr int NB=Model::NBIN, NTG=Model::NT*Model::NG;
    auto& val=tr.val; auto& from=tr.from;
    const __m128 INF=_mm_set1_ps(std::numeric_limits<float>::infinity());
    __m128 cost=_mm_blend_ps(INF,_mm_setzero_ps(),1);
    __m128i a1=_mm_setzero_si128(), a2=_mm_setzero_si128();
    if(start>0){ cost=_mm_load_ps(tr.cost[start]); a1=_mm_load_si128((const __m128i*)tr.a1[start]); a2=_mm_load_si128((const __m128i*)tr.a2[start]); }
    const __m128i qmask=_mm_setr_epi32(0,0,-1,-1), qrow=_mm_setr_epi32(0,0,Model::NNB*NTG,Model::NNB*NTG);
    const __m128i one=_mm_set1_epi32(1), zero=_mm_setzero_si128(), vNB=_mm_set1_epi32(NB);
    const __m128i srcA=_mm_setr_epi32(0,2,0,2), srcB=_mm_setr_epi32(1,3,1,3);
    for(int i=start;i<n;++i){
        _mm_store_ps(tr.cost[i],cost); _mm_store_si128((__m128i*)tr.a1[i],a1); _mm_store_si128((__m128i*)tr.a2[i],a2);
        const float u=y[i], su=std::copysign(1.f,u);
        const int32_t kb0=int32_t(std::floor(u*0.5f)), kb1=int32_t(std::floor((u+su)*0.5f));
        const __m128i kb=_mm_setr_epi32(kb0,kb0,kb1,kb1);
        const __m128i odd=_mm_and_si128(kb,one);
        const __m128i ke=_mm_add_epi32(kb,odd), ko=_mm_sub_epi32(_mm_add_epi32(kb,one),odd);
        const auto value=[&](__m128i k){ const __m128i sg=_mm_sub_epi32(_mm_cmplt_epi32(k,zero),_mm_cmpgt_epi32(k,zero));
                                         return _mm_sub_epi32(_mm_slli_epi32(k,1),_mm_and_si128(sg,qmask)); };
        const __m128i ve=value(ke), vo=value(ko);
        const __m128 vu=_mm_set1_ps(u);
        const __m128 de=_mm_sub_ps(vu,_mm_cvtepi32_ps(ve)), dq=_mm_sub_ps(vu,_mm_cvtepi32_ps(vo));
        // neighbourhood bucket of the survivor path: clamp(1 + floor(log2 s), 0, NNB-1)
        const __m128i sN=_mm_add_epi32(_mm_and_si128(a1,_mm_set1_epi32(-int(pos[i]>0))),_mm_and_si128(a2,_mm_set1_epi32(-int(pos[i]>1))));
        const __m128i nb=_mm_min_epi32(_mm_max_epi32(_mm_add_epi32(tcq_floor_log2(sN),one),zero),_mm_set1_epi32(Model::NNB-1));
        const __m128i row=_mm_mullo_epi32(_mm_add_epi32(_mm_add_epi32(qrow,_mm_mullo_epi32(nb,_mm_set1_epi32(NTG))),_mm_set1_epi32(int(tmp[i])*Model::NG+int(grp[i]))),_mm_set1_epi32(TCQ_W));
        const auto rate=[&](__m128i k)->__m128{
            const __m128i a=_mm_abs_epi32(k);
            const __m128i idx=_mm_add_epi32(row,_mm_min_epi32(a,vNB));
            const __m128i tl=_mm_sub_epi32(_mm_max_epi32(a,vNB),_mm_set1_epi32(NB-1));
            const __m128 tail=_mm_and_ps(_mm_castsi128_ps(_mm_cmpgt_epi32(a,_mm_set1_epi32(NB-1))),
                                         _mm_cvtepi32_ps(_mm_add_epi32(_mm_slli_epi32(tcq_floor_log2(tl),1),one)));
#if defined(__AVX2__)
            const __m128 r=_mm_i32gather_ps(tab,idx,4);
#else
            alignas(16) int32_t ix[4]; _mm_store_si128((__m128i*)ix,idx);
            const __m128 r=_mm_setr_ps(tab[ix[0]],tab[ix[1]],tab[ix[2]],tab[ix[3]]);
#endif
            return _mm_add_ps(r,tail);
        };
#if defined(__AVX2__)
        const __m128 r0=_mm_i32gather_ps(tab,row,4);
#else
        alignas(16) int32_t rx[4]; _mm_store_si128((__m128i*)rx,row);
        const __m128 r0=_mm_setr_ps(tab[rx[0]],tab[rx[1]],tab[rx[2]],tab[rx[3]]);
#endif
        const __m128 vlam=_mm_set1_ps(lam*(price?price[i]:1.f));
        const __m128 dw=_mm_set1_ps(weights?weights[i]:1.f);
        const __m128 uz=_mm_mul_ps(vu,vu);
        const __m128 loss=_mm_mul_ps(uz,_mm_set1_ps(missing?missing[i]:0.f));
        const __m128 e0=_mm_mul_ps(dw,_mm_add_ps(uz,loss));
        const __m128 ee=_mm_mul_ps(dw,_mm_add_ps(_mm_mul_ps(de,de),_mm_and_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(ve,zero)),loss)));
        const __m128 eo=_mm_mul_ps(dw,_mm_mul_ps(dq,dq));
        // J = lambda R + e^2 as one explicit fused op where FMA exists, independent of the
        // compiler's contraction policy.
#if defined(__FMA__)
        const __m128 je=_mm_fmadd_ps(vlam,rate(ke),ee);
        const __m128 jz=_mm_fmadd_ps(vlam,r0,e0);
        const __m128 jo=_mm_fmadd_ps(vlam,rate(ko),eo);
#else
        const __m128 je=_mm_add_ps(ee,_mm_mul_ps(vlam,rate(ke)));
        const __m128 jz=_mm_add_ps(e0,_mm_mul_ps(vlam,r0));
        const __m128 jo=_mm_add_ps(eo,_mm_mul_ps(vlam,rate(ko)));
#endif
        const __m128 z=_mm_cmplt_ps(jz,je);
        const __m128 JE=_mm_add_ps(cost,_mm_blendv_ps(je,jz,z));
        const __m128i VE=_mm_andnot_si128(_mm_castps_si128(z),ve);
        const __m128 JO=_mm_add_ps(cost,jo);
        const __m128 A=_mm_shuffle_ps(JE,JO,_MM_SHUFFLE(2,0,2,0)), B=_mm_shuffle_ps(JO,JE,_MM_SHUFFLE(3,1,3,1));
        const __m128i VA=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(VE),_mm_castsi128_ps(vo),_MM_SHUFFLE(2,0,2,0)));
        const __m128i VB=_mm_castps_si128(_mm_shuffle_ps(_mm_castsi128_ps(vo),_mm_castsi128_ps(VE),_MM_SHUFFLE(3,1,3,1)));
        const __m128i A1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(2,0,2,0)), B1=_mm_shuffle_epi32(a1,_MM_SHUFFLE(3,1,3,1));
        const __m128 w=_mm_cmplt_ps(B,A); const __m128i wi=_mm_castps_si128(w);
        cost=_mm_blendv_ps(A,B,w);
        const __m128i v=_mm_blendv_epi8(VA,VB,wi);
        _mm_store_si128((__m128i*)val[i],v);
        _mm_store_si128((__m128i*)from[i],_mm_blendv_epi8(srcA,srcB,wi));
        a2=_mm_blendv_epi8(A1,B1,wi); a1=_mm_abs_epi32(v);
    }
    _mm_store_ps(tr.cost[n],cost); _mm_store_si128((__m128i*)tr.a1[n],a1); _mm_store_si128((__m128i*)tr.a2[n],a2);
    alignas(16) float c[4]; _mm_store_ps(c,cost);
    int st=0; for(int s2=1;s2<4;++s2) st=c[s2]<c[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#else
inline void tcq_quantize_fear(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0,const float* weights=nullptr,const float* missing=nullptr,const float* price=nullptr){
    constexpr float INF=std::numeric_limits<float>::infinity();
    constexpr int NB=Model::NBIN;
    const auto rate=[&](const float* r,uint32_t a)->float{
        const uint32_t t=std::max(a,uint32_t(NB))-uint32_t(NB-1);
        return r[std::min(a,uint32_t(NB))]+float(a>=uint32_t(NB))*float(2*(31-__builtin_clz(t))+1);
    };
    constexpr uint8_t PRED[4][2][2]={{{0,0},{1,1}},{{2,0},{3,1}},{{0,1},{1,0}},{{2,1},{3,0}}};
    float cost[4]={0.f,INF,INF,INF}; int32_t a1[4]={},a2[4]={};
    auto& val=tr.val; auto& from=tr.from;
    if(start>0) for(int s2=0;s2<4;++s2){ cost[s2]=tr.cost[start][s2]; a1[s2]=tr.a1[start][s2]; a2[s2]=tr.a2[start][s2]; }
    for(int i=start;i<n;++i){
        for(int s2=0;s2<4;++s2){ tr.cost[i][s2]=cost[s2]; tr.a1[i][s2]=a1[s2]; tr.a2[i][s2]=a2[s2]; }
        const float u=y[i], su=std::copysign(1.f,u);
        float ce[2][3]; int32_t cv[2][3]; uint32_t ca[2][3];
        for(int q=0;q<2;++q){
            const int32_t kb=int32_t(std::floor((u+float(q)*su)*0.5f));
            const int32_t odd=kb&1, ks[3]={kb+odd,0,kb+1-odd};
            for(int c=0;c<3;++c){ const int32_t v=tcq_value(ks[c],2*q); const float e=u-float(v);
                ce[q][c]=(weights?weights[i]:1.f)*(e*e+float(v==0)*(missing?missing[i]:0.f)*u*u); cv[q][c]=v; ca[q][c]=uint32_t(std::abs(ks[c])); }
        }
        const int rb=int(tmp[i])*Model::NG+int(grp[i]);
        float bj[4][2]; int32_t bv[4][2];
        for(int st=0;st<4;++st){
            const int q=st>>1;
            const int sN=(pos[i]>0)*a1[st]+(pos[i]>1)*a2[st];
            const float* r=tab+((q*Model::NNB+nb_bucket(sN))*Model::NT*Model::NG+rb)*TCQ_W;
            const float lp=lam*(price?price[i]:1.f);
            const float je=ce[q][0]+lp*rate(r,ca[q][0]), jz=ce[q][1]+lp*r[0], jo=ce[q][2]+lp*rate(r,ca[q][2]);
            const bool z=jz<je;
            bj[st][0]=cost[st]+(z?jz:je); bv[st][0]=z?0:cv[q][0];
            bj[st][1]=cost[st]+jo;        bv[st][1]=cv[q][2];
        }
        float nc[4]; int32_t n1[4],n2[4];
        for(int ns=0;ns<4;++ns){
            const int s0=PRED[ns][0][0],p0=PRED[ns][0][1],s1=PRED[ns][1][0],p1=PRED[ns][1][1];
            const bool w=bj[s1][p1]<bj[s0][p0];
            const int sf=w?s1:s0, pf=w?p1:p0;
            nc[ns]=bj[sf][pf]; val[i][ns]=bv[sf][pf]; from[i][ns]=sf;
            n1[ns]=std::abs(bv[sf][pf]); n2[ns]=a1[sf];
        }
        for(int s2=0;s2<4;++s2){ cost[s2]=nc[s2]; a1[s2]=n1[s2]; a2[s2]=n2[s2]; }
    }
    for(int s2=0;s2<4;++s2){ tr.cost[n][s2]=cost[s2]; tr.a1[n][s2]=a1[s2]; tr.a2[n][s2]=a2[s2]; }
    int st=0; for(int s2=1;s2<4;++s2) st=cost[s2]<cost[st]?s2:st;
    for(int i=n-1;i>=0;--i){ out[i]=val[i][st]; st=from[i][st]; }
}
#endif

// ---------------------------------------------------------------- dependent quantisation (4-state TCQ)
// Q0 (states 0,1): v = 2k;  Q1 (states 2,3): v = 2k - sgn(k);  next = T[state][k & 1].
// Per tile one zero flag; inside a non-zero tile each coordinate codes |k| unary with contexted bins (quantiser
// Q0|Q1, neighbourhood, temporal, group), sign in bypass.
inline bool encode_tcq(Encoder& e,Model& md,int m,const int32_t* q,const uint8_t* grp,const uint8_t* tmp,int ch,int& st){
    const int N=1<<m; int any=0; for(int i=0;i<N;++i) any|=q[i];
    if(m>0){ Bit& zb=zero_ctx(md,m,tmp[0],grp[0],ch); const unsigned nz=any!=0; e.put(zb.p0(),nz); zb.update(nz);
        if(!nz){ for(int i=0;i<N;++i) st=TCQ_NEXT[st][0]; return true; } }
    for(int i=0;i<N;++i){
        const int32_t k=tcq_index(q[i],st); if(tcq_value(k,st)!=q[i]) return false;
        const int s=std::abs(i>0?q[i-1]:0)+std::abs(i>1?q[i-2]:0);
        const uint32_t a=uint32_t(k<0?-k:k);
        put_unary(e,coord_ctx(md,st<2?0:1,s,tmp[i],grp[i]),a); if(a) e.bypass(k<0);
        st=TCQ_NEXT[st][a&1u];
    }
    return true;
}
inline void decode_tcq(Decoder& d,Model& md,int m,int32_t* q,const uint8_t* grp,const uint8_t* tmp,int ch,int& st){
    const int N=1<<m;
    if(m>0){ Bit& zb=zero_ctx(md,m,tmp[0],grp[0],ch); const unsigned nz=d.get(zb.p0()); zb.update(nz);
        if(!nz){ std::memset(q,0,sizeof(int32_t)*size_t(N)); for(int i=0;i<N;++i) st=TCQ_NEXT[st][0]; return; } }
    for(int i=0;i<N;++i){
        const int s=std::abs(i>0?q[i-1]:0)+std::abs(i>1?q[i-2]:0);
        const uint32_t a=get_unary(d,coord_ctx(md,st<2?0:1,s,tmp[i],grp[i]));
        int32_t k=int32_t(a); if(a && d.bypass()) k=-k;
        q[i]=tcq_value(k,st); st=TCQ_NEXT[st][a&1u];
    }
}

} // namespace lx_tcq

namespace lx_tile {

constexpr int BANDS=48, HF0=40, KMAX=1024;
constexpr double CUT_HZ=16590.0;

inline int cut_bins(int k){ return std::clamp(int(std::llround(CUT_HZ*(2.0*double(k))/48000.0)),0,k); }

struct Geom {
    const int* edge;      // ERB edges, BANDS+1 entries
    int k;                // transform size
    int istart;           // first intensity band (BANDS if IS off)
    uint8_t sfc_mask;     // bit j: band HF0+j is SFC
    uint8_t esc_mask;     // bit j: band HF0+j above cut is directly coded
    int cut;              // cut_bins(k)
    bool mono=false;      // v0.57, header flag 0x0800: mono core, channel 1 (S) carries no coordinates at all
};

// Segments: [0,HF0) and [HF0,48). [0,HF0) does not depend on SFC decisions.
inline int segments(int (*seg)[2]){ seg[0][0]=0; seg[0][1]=HF0; seg[1][0]=HF0; seg[1][1]=BANDS; return 2; }

inline bool is_cut(const Geom& g,int b){ return b>=HF0 && g.edge[b]>=g.cut; }
inline bool is_direct(const Geom& g,int b,int ch){
    if(b>=HF0 && ((g.sfc_mask>>(b-HF0))&1u)) return false;
    if(ch==1 && (g.mono || b>=g.istart)) return false;
    if(is_cut(g,b) && !((g.esc_mask>>(b-HF0))&1u)) return false;
    return true;
}
// Gather direct bins of bands [b0,b1) for channel ch.  Returns count.
inline int gather(const Geom& g,int ch,int b0,int b1,int16_t* bins,uint8_t* band){
    int n=0;
    for(int b=b0;b<b1;++b){
        if(!is_direct(g,b,ch)) continue;
        for(int i=g.edge[b];i<g.edge[b+1];++i){ bins[n]=int16_t(i); band[n]=uint8_t(b); ++n; }
    }
    return n;
}
// Tile order of the next tile for `rem` remaining coordinates.
inline int next_m(int rem){ return rem>=64?6:(31-__builtin_clz(unsigned(rem))); }

// Decoder-synchronous temporal history (previous frame's q per channel).
struct History {
    std::array<std::array<int32_t,KMAX>,2> q{};
    std::array<int,2> k{{0,0}};
};

// Per-coordinate temporal state from the previous frame of the same channel and
// transform size: 0 = unavailable, 1 = zero, 2 = |q| sum <= 2, 3 = larger.
inline void tile_ctx(const History& h,int ch,int k,const int16_t* bins,const uint8_t* band,int n,uint8_t* grp,uint8_t* tmp){
    const bool same=(h.k[size_t(ch)]==k);
    const auto& pq=h.q[size_t(ch)];
    for(int t=0;t<n;++t){
        const int i=bins[t];
        grp[t]=uint8_t(std::min<int>(lx_tcq::Model::NG-1,band[t]>>3));
        if(!same){ tmp[t]=0; continue; }
        const int j=std::min(i^1,k-1);
        const int a=std::abs(pq[size_t(i)])+std::abs(pq[size_t(j)]);
        tmp[t]=uint8_t(a==0?1:(a<=2?2:3));
    }
}

// ------------------------------------------------------------------ encoder
// qa/qb: final integer coordinates of the frame (non-direct bins are 0). Returns false if a coordinate is not on
// the grid of its trellis state.
template<class QArr>
inline bool encode_frame(lx_tcq::Encoder& e,lx_tcq::Model& md,History& h,const Geom& g,const QArr& qa,const QArr& qb){
    e.reserve(size_t(BANDS)+size_t(2*5)*lx_tcq::Encoder::EVENTS_PER_COEF);   // escape flags
    for(int b=HF0;b<BANDS;++b){
        if(!is_cut(g,b) || ((g.sfc_mask>>(b-HF0))&1u)) continue;
        lx_tcq::Bit& f=md.esc[size_t(b-HF0)]; const unsigned bit=(g.esc_mask>>(b-HF0))&1u;
        e.put(f.p0(),bit); f.update(bit);
    }
    alignas(64) int16_t bins[KMAX]; alignas(64) uint8_t band[KMAX],grp[KMAX],tmp[KMAX];
    alignas(64) int32_t v[64];
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        int sg[BANDS][2]; const int ns=segments(sg);
        for(int si=0;si<ns;++si){
            const int n=gather(g,ch,sg[si][0],sg[si][1],bins,band);
            tile_ctx(h,ch,g.k,bins,band,n,grp,tmp);
            int tst=0;   // TCQ state restarts at every segment
            for(int p=0;p<n;){
                const int m=next_m(n-p), N=1<<m;
                e.reserve(size_t(N)*lx_tcq::Encoder::EVENTS_PER_COEF+2);
                for(int t=0;t<N;++t) v[t]=q[size_t(bins[p+t])];
                if(!lx_tcq::encode_tcq(e,md,m,v,grp+p,tmp+p,ch,tst)) return false;
                p+=N;
            }
        }
    }
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        for(int i=0;i<g.k;++i) h.q[size_t(ch)][size_t(i)]=q[size_t(i)];
        h.k[size_t(ch)]=g.k;
    }
    return true;
}

// ------------------------------------------------------------------ decoder
// Reads the escape flags first (they complete Geom), then all tiles.
template<class QArr>
[[gnu::noinline]] inline void decode_frame(lx_tcq::Decoder& d,lx_tcq::Model& md,History& h,Geom& g,QArr& qa,QArr& qb){
    g.esc_mask=0;
    for(int b=HF0;b<BANDS;++b){
        if(!is_cut(g,b) || ((g.sfc_mask>>(b-HF0))&1u)) continue;
        lx_tcq::Bit& f=md.esc[size_t(b-HF0)]; const unsigned bit=d.get(f.p0()); f.update(bit);
        g.esc_mask|=uint8_t(bit<<(b-HF0));
    }
    std::fill(qa.begin(),qa.begin()+g.k,0); std::fill(qb.begin(),qb.begin()+g.k,0);
    alignas(64) int16_t bins[KMAX]; alignas(64) uint8_t band[KMAX],grp[KMAX],tmp[KMAX];
    alignas(64) int32_t v[64];
    for(int ch=0;ch<2;++ch){
        auto& q=ch?qb:qa;
        int sg[BANDS][2]; const int ns=segments(sg);
        for(int si=0;si<ns;++si){
            const int n=gather(g,ch,sg[si][0],sg[si][1],bins,band);
            tile_ctx(h,ch,g.k,bins,band,n,grp,tmp);
            int tst=0;
            for(int p=0;p<n;){
                const int m=next_m(n-p), N=1<<m;
                lx_tcq::decode_tcq(d,md,m,v,grp+p,tmp+p,ch,tst);
                for(int t=0;t<N;++t) q[size_t(bins[p+t])]=v[t];
                p+=N;
            }
        }
    }
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        for(int i=0;i<g.k;++i) h.q[size_t(ch)][size_t(i)]=q[size_t(i)];
        h.k[size_t(ch)]=g.k;
    }
}

} // namespace lx_tile
