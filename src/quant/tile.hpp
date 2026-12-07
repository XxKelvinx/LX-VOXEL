#pragma once
// LX-VOXEL coefficient coding: trellis coded quantisation (TCQ) as in JPEG 2000 Part 2 and the direct-coordinate tiling.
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
// Coefficients: TCQ exactly as in JPEG 2000 Part 2 (ITU-T T.801 (08/2002) | ISO/IEC 15444-2, Annex D): eight states,
// two union quantisers A0 and A1, the state moves on the parity of the index and restarts at every segment (v0.64;
// up to v0.63 a 4-state dependent quantisation). Only the entropy coding of the index is ours: per tile one adaptive
// zero flag; per coordinate |q| unary with NBIN contexted bins and an Exp-Golomb-0 tail in bypass bits, sign with an
// adaptive bit.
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
#include "dsp/compiler.hpp"
#include <cstdlib>
#if defined(__SSE4_1__)
#include <immintrin.h>
#elif defined(LXVOXEL_TCQ_NEON) || ((defined(__aarch64__) || defined(_M_ARM64)) && !defined(__AARCH64EB__))
// AArch64 (little endian): the trellis search uses NEON. 32-bit ARM stays with the scalar search.
#include <arm_neon.h>
#ifndef LXVOXEL_TCQ_NEON
#define LXVOXEL_TCQ_NEON 1
#endif
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#endif

LX_ISA_BEGIN   // one copy per instruction set (dsp/compiler.hpp)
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
    // v0.64.2 speed: the coder state of one frame in locals. The members above are loaded and stored by every event
    // (x[lane] is indexed by a variable, so it lives in memory); here a is the state of the next event and b the
    // other one, and the two swap after each event. Same arithmetic, same byte order, same errors.
    struct Local {
        uint32_t a=0,b=0; const uint8_t* cur=nullptr; const uint8_t* end=nullptr; unsigned odd=0;
        unsigned get(uint16_t p0){
            using namespace detail;
            uint32_t s=a;
            const uint32_t r=s&(TOT-1);
            const unsigned bit=r>=p0;
            const uint32_t f=bit?(TOT-p0):p0, c=bit?p0:0u;
            s=f*(s>>PREC)+r-c;
            while(s<RL){ if(cur==end) throw std::runtime_error("TCQ coder underflow"); s=(s<<8)|*cur++; }
            a=b; b=s; odd^=1u;
            return bit;
        }
        unsigned bypass(){ return get(uint16_t(detail::TOT/2)); }
        uint32_t bypass_bits(unsigned k){ uint32_t v=0; for(unsigned i=0;i<k;++i) v=(v<<1)|bypass(); return v; }
    };
    Local open() const { Local l; l.a=x[lane]; l.b=x[lane^1u]; l.cur=p+pos; l.end=p+n; return l; }
    void close(const Local& l){
        pos=size_t(l.cur-p);
        if(l.odd){ x[lane^1u]=l.a; x[lane]=l.b; lane^=1u; } else { x[lane]=l.a; x[lane^1u]=l.b; }
    }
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
// Coefficient classes: 0 = union quantiser A0, 1 = union quantiser A1.
struct Model {
    static constexpr int NCLS=2;
    static constexpr int NNB=6;     // neighbourhood magnitude bucket
    static constexpr int NT=4;      // temporal state: n/a, 0, small, large
    static constexpr int NG=6;      // band group
    static constexpr int NBIN=6;    // contexted unary bins
    std::array<Bit,NCLS*NNB*NT*NG*NBIN> bins{};
    std::array<Bit,7*NT*NG*2> zero_block{};   // per (m, temporal, band group, ch)
    std::array<Bit,64> esc{};                  // escape flags (cut-band direct escapes)
    std::array<Bit,6> sgn{};                   // sign of the index per (union quantiser, min(|q|,3))
};

static inline int nb_bucket(int s){ if(s<=0) return 0; const int b=1+(31-lx_clz32(unsigned(s))); return b<Model::NNB-1?b:Model::NNB-1; }

// Exp-Golomb order 0 in bypass bits for unary overflow.
static inline void put_eg0(Encoder& e,uint32_t u){
    const uint32_t v=u+1u; const unsigned k=31u-unsigned(lx_clz32(v));
    for(unsigned i=0;i<k;++i) e.bypass(0); e.bypass(1);
    e.bypass_bits(v&((1u<<k)-1u),k);
}
template<class D> static inline uint32_t get_eg0(D& d){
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
template<class D> static inline uint32_t get_unary(D& d,Bit* ctx){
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

// ---------------------------------------------------------------- TCQ tables (JPEG 2000 Part 2)
// ITU-T T.801 (08/2002) | ISO/IEC 15444-2, Annex D: eight states, union quantisers A0 = D0 u D2 and A1 = D1 u D3
// (Figure D.2), A(s) of Table D.4, state update of Table D.5, "A1 negation" of Table D.3, initial state 0,
// reconstruction parameter r = 0.
constexpr uint8_t J2K_NEXT[8][2]={{0,4},{4,0},{1,5},{5,1},{6,2},{2,6},{7,3},{3,7}};   // Table D.5: S(s, q even | odd)
static inline int j2k_set(int s){ return (s>>1)&1; }                                      // Table D.4: A(s), 0 = A0, 1 = A1
// Figure D.2, reconstruction level of union index q in units of half a step (the grid of all levels is Z):
//   A0: ... -4 -2 0 1 3 5 ...     A1: ... -5 -3 -1 0 2 4 ...
static inline int32_t j2k_level(int32_t q,int a){ return a==0 ? 2*q-int32_t(q>0) : 2*q+int32_t(q<0); }
static inline bool j2k_index(int32_t v,int a,int32_t& q){   // false: v is not a level of the union quantiser
    if(a==0){ if(v<=0){ if(v&1) return false; q=v/2; } else { if(!(v&1)) return false; q=(v+1)/2; } }
    else    { if(v<0){ if(!(v&1)) return false; q=(v-1)/2; } else { if(v&1) return false; q=v/2; } }
    return true;
}
static inline int32_t j2k_neg(int32_t q,int a){ return (a==1 && (q==1 || q==-1)) ? -q : q; }   // Table D.3: A1 negation
static inline int j2k_sctx(int a,uint32_t mag){ return a*3+int(std::min(mag,3u))-1; }           // sign context, mag >= 1

// ---------------------------------------------------------------- rate model
// Exact code length (bits) of a vector under the *current* adaptive model,
// without updating it: the encoder's rate term for D + lambda*R decisions.
struct Log2Tab { std::array<float,4096> c0{},c1{}; Log2Tab(){ for(int p=1;p<4096;++p){ c0[size_t(p)]=-float(std::log2(double(p)/4096.0)); c1[size_t(p)]=-float(std::log2(1.0-double(p)/4096.0)); } } };
inline const Log2Tab& log2tab(){ static const Log2Tab t; return t; }
static inline float bitcost(const Bit& b,unsigned bit){ const auto& T=log2tab(); const uint16_t p=b.p0(); return bit?T.c1[p]:T.c0[p]; }
static inline float unary_cost(const Bit* ctx,uint32_t t){
    float c=0.f;
    for(int j=0;j<Model::NBIN;++j){ if(t==uint32_t(j)) return c+bitcost(ctx[j],0); c+=bitcost(ctx[j],1); }
    const uint32_t v=t-uint32_t(Model::NBIN)+1u; const unsigned k=31u-unsigned(lx_clz32(v));
    return c+float(2*k+1);
}
// lambda of the trellis cost e^2 + lambda * R: the trellis selects among all points of the union grid Z (step 1),
// so the marginal trade-off is the high-rate slope of that grid: dD/dR = -2 ln2 * 1/12.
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
// Code-length table of the current model, built once per frame (the model only changes when a frame is entropy
// coded). Three parts:
//   [0, TCQ_SGN)       row = (A0|A1, neighbourhood, temporal, group): entry a<NB = unary(a), entry NB = all-continue
//                      prefix (the EG0 tail is added per value)
//   [TCQ_SGN, +12)     bits of the sign, [2*context + negative]
//   [TCQ_FT, TCQ_TAB)  the rows again as [temporal*NG + group][A0|A1][column][8 neighbourhood slots] for the search
static inline int tcq_slot(int nb){ return Model::NNB-1-nb; }   // slot of a neighbourhood bucket in the 8-slot rows
//   [TCQ_ZS, +NT*NG)   per context: the cheapest zero in the slot of an all-zero neighbourhood (both union quantisers)
//   [TCQ_ZA, +NT*NG)   per context: the cheapest zero in any slot
//   [TCQ_NZ, +NT*NG)   per context: the cheapest non-zero column in any slot (without tail and sign bits)
constexpr int TCQ_ROWS=2*Model::NNB*Model::NT*Model::NG, TCQ_W=Model::NBIN+1, TCQ_SGN=TCQ_ROWS*TCQ_W, TCQ_FT=TCQ_SGN+16,
              TCQ_ZS=TCQ_FT+Model::NT*Model::NG*2*TCQ_W*8, TCQ_ZA=TCQ_ZS+Model::NT*Model::NG, TCQ_NZ=TCQ_ZA+Model::NT*Model::NG,
              TCQ_TAB=TCQ_NZ+Model::NT*Model::NG;
inline void tcq_rate_table(const Model& md,float* tab){
    constexpr int NB=Model::NBIN;
    for(int q=0;q<2;++q) for(int nb=0;nb<Model::NNB;++nb) for(int t=0;t<Model::NT;++t) for(int g=0;g<Model::NG;++g){
        const Bit* ctx=&md.bins[size_t((((q*Model::NNB+nb)*Model::NT+t)*Model::NG+g)*NB)];
        float* r=tab+(((q*Model::NNB+nb)*Model::NT+t)*Model::NG+g)*TCQ_W; float cum=0.f;
        for(int j=0;j<NB;++j){ r[j]=cum+bitcost(ctx[j],0); cum+=bitcost(ctx[j],1); }
        r[NB]=cum;
    }
    float* x=tab+TCQ_SGN;
    for(int c=0;c<6;++c){ x[2*c]=bitcost(md.sgn[size_t(c)],0); x[2*c+1]=bitcost(md.sgn[size_t(c)],1); }
    for(int c=12;c<16;++c) x[c]=0.f;
    for(int rb=0;rb<Model::NT*Model::NG;++rb) for(int q=0;q<2;++q) for(int j=0;j<TCQ_W;++j){
        float* f=tab+TCQ_FT+((rb*2+q)*TCQ_W+j)*8;
        for(int sl=0;sl<8;++sl) f[sl]=sl<Model::NNB?tab[((q*Model::NNB+tcq_slot(sl))*Model::NT*Model::NG+rb)*TCQ_W+j]:0.f;
    }
    for(int rb=0;rb<Model::NT*Model::NG;++rb){   // minima for the zero-tail test of the search
        float za=std::numeric_limits<float>::infinity(), nz=za;
        for(int q=0;q<2;++q){ const float* f=tab+TCQ_FT+((rb*2+q)*TCQ_W)*8;
            for(int sl=0;sl<Model::NNB;++sl){ za=std::min(za,f[sl]); for(int j=1;j<TCQ_W;++j) nz=std::min(nz,f[j*8+sl]); } }
        const int s0=tcq_slot(0);
        tab[TCQ_ZS+rb]=std::min(tab[TCQ_FT+((rb*2)*TCQ_W)*8+s0],tab[TCQ_FT+((rb*2+1)*TCQ_W)*8+s0]); tab[TCQ_ZA+rb]=za; tab[TCQ_NZ+rb]=nz;
    }
}
static inline const float* tcq_ft(const float* tab,int rb,int set,int j){ return tab+TCQ_FT+(((rb*2+set)*TCQ_W)+j)*8; }

// Optional per-coefficient term eta_i: J = (u-v)^2 + lambda*price*R - eta_i*v^2 (nullptr = none). The encoder sets
// it only for bands that must decode to zero (v0.48 fix, eta = -1e9: every non-zero candidate is prohibitive).
inline thread_local const float* g_tcq_eta=nullptr;

// Candidate arithmetic, written out operation by operation (explicit fused multiply-add) so that the scalar search
// and the vector search give the same bits whatever the compiler's contraction policy is.
static inline float tcq_fmadd(float a,float b,float c){   // a*b + c
#if defined(__FMA__) || defined(LXVOXEL_TCQ_NEON)
    return std::fma(a,b,c);
#else
    return a*b+c;
#endif
}
static inline float tcq_fnmadd(float a,float b,float c){   // c - a*b
#if defined(__FMA__) || defined(LXVOXEL_TCQ_NEON)
    return std::fma(-a,b,c);
#else
    return c-a*b;
#endif
}
// floor(log2 x), x > 0, through the float exponent (exact below 2^24)
static inline int32_t tcq_fl2(int32_t x){ const float f=float(x); uint32_t b; std::memcpy(&b,&f,4); return int32_t(b>>23)-127; }
static inline float tcq_bits(uint32_t a,float sign){   // bits on top of the table entry: escape tail of the unary code + sign for a != 0
    constexpr uint32_t NB=uint32_t(Model::NBIN);
    const float tail=a>=NB ? float(2*tcq_fl2(int32_t(std::max(a,NB)-(NB-1u)))+1) : 0.f;
    return tail+(a!=0u?sign:0.f);
}
static inline float tcq_dist(float u,int32_t v,float et){ const float vf=float(v), d=u-vf; return tcq_fnmadd(et*vf,vf,d*d); }
// Nearest level of the even-index and of the odd-index sub-quantiser of A0:
// even indices give {.. -8 -4 0 3 7 11 ..}, odd indices {.. -6 -2 1 5 9 ..}; ties go towards zero.
// A1 is the mirror image, A1(u) = -A0(-u).
static inline void j2k_a0(float u,float& le,float& lo){
    const float uq=u*0.25f;
    le=u>1.5f ? tcq_fmadd(std::ceil(uq-0.25f),4.f,-1.f) : std::floor(uq+0.5f)*4.f;
    lo=u>=-0.5f ? tcq_fmadd(std::ceil(uq-0.75f),4.f,1.f) : tcq_fmadd(std::floor(uq),4.f,2.f);
}
// Candidates of one coefficient per union quantiser: [0] nearest level with an even index (not zero), [1] zero,
// [2] nearest level with an odd index. v = level, j = column of the rate table (min(|index|, NBIN)), D = distortion
// plus lambda times the bits on top of the table entry. Cost of a branch: J = D + lambda * table.
struct TcqCand { int32_t v[2][3], j[2][3]; float D[2][3]; };
static inline void j2k_cands(float u,float lp,float et,const float* x,TcqCand& c){
    for(int a=0;a<2;++a){
        float l[2]; j2k_a0(a?-u:u,l[0],l[1]);
        for(int p=0;p<2;++p){
            const int32_t v=int32_t(a?-l[p]:l[p]);
            const bool outer=a?v<0:v>0;                                              // the side on which |index| = (|level|+1)/2
            const uint32_t m=uint32_t(std::abs(v)+int32_t(outer))>>1;
            const bool neg=a?(outer!=(m==1u)):v<0;                                   // coded sign (A1 negation)
            const int k=p?2:0;
            c.v[a][k]=v; c.j[a][k]=int32_t(std::min(m,uint32_t(Model::NBIN)));
            c.D[a][k]=tcq_fmadd(lp,tcq_bits(m,x[2*(a*3+int(std::min(std::max(m,1u),3u))-1)+int(neg)]),tcq_dist(u,v,et));
        }
        c.v[a][1]=0; c.j[a][1]=0; c.D[a][1]=u*u;
    }
}

// Zero tail (v0.64.3). Most of a segment at low rates is a run of small coefficients at its end, and the search
// returns zeros for it. The vector searches cut that run short without changing the result:
//   - the tail is the run of |u| < 0.5 at the end of the segment, entered two coefficients late and at a multiple of 8;
//   - a lane is "pure" there when its neighbourhood is all zero. If a pure lane takes the zero of every tail
//     coefficient, its cost is the cost at the entry plus the zero costs in the all-zero slot, added one by one in
//     float exactly as the recursion would add them. These eight chains are computed (one add and one permutation
//     per coefficient instead of the whole recursion step);
//   - every other path through the tail has a non-zero level in it or starts in a lane that is not pure. Its cost
//     is at least  cmin + sum(zs) + pmin  (cmin = cheapest lane at the entry, zs = cheapest zero of the coefficient
//     in the all-zero slot, pmin = the least a non-zero level costs more than that, the dearer zeros of the two
//     coefficients after it included), or  cimp + sum(zs) - d0 - d1  for a start in a lane that is not pure.
// If the cheapest chain is below both bounds by more than the rounding of the additions, the recursion would end
// in that chain: every survivor it could lose to costs more. The output is then zeros in the tail and the back
// trace from the lane the chain started in. Otherwise the recursion simply continues. Float additions are
// monotonic, so the comparison of the real numbers with a margin for the rounding decides the float comparisons
// of the recursion. LXVOXEL_TCQ_TAILCHECK runs the full search next to every cut and compares.
#if !defined(LXVOXEL_TCQ_TAIL_MIN)
#define LXVOXEL_TCQ_TAIL_MIN 32   // shortest tail that is cut; a value above TCQ_MAXN turns the cut off
#endif
constexpr int TCQ_TAIL_MIN=LXVOXEL_TCQ_TAIL_MIN;
constexpr uint8_t TCQ_EVEN_PARENT[8]={0,2,5,7,1,3,4,6};   // state before an even index (Table D.5)
struct TcqTail { float z0[TCQ_MAXN+8], z1[TCQ_MAXN+8], lp[TCQ_MAXN+8]; double P=0, pmin=0, d0=0, d1=0; };
#if defined(LXVOXEL_TCQ_TAILCHECK)
struct TcqTailStat { unsigned long long tried=0, cut=0, coef=0, total=0, bad=0;
    ~TcqTailStat(){ std::fprintf(stderr,"TCQTAIL tried=%llu cut=%llu coefficients_cut=%llu of %llu mismatches=%llu\n",tried,cut,coef,total,bad); } };
inline TcqTailStat& tcq_tail_stat(){ static TcqTailStat s; return s; }
inline thread_local bool g_tcq_notail=false;
#endif
// first coefficient of the tail, or n if there is none worth cutting; r = first coefficient the recursion computes
static inline int tcq_tail_from(const float* y,int n,int r){
#if defined(LXVOXEL_TCQ_TAILCHECK)
    if(g_tcq_notail) return n;
    tcq_tail_stat().total+=uint64_t(n-r);
#endif
    int k=n; while(k>0 && std::fabs(y[k-1])<0.5f) --k;
    const int s=std::max(r,(k+9)&~7);
    return n-s>=TCQ_TAIL_MIN?s:n;
}
// zero costs of the tail coefficients in the all-zero slot (same arithmetic as the recursion) and the bounds
static inline void tcq_tail_pre(const float* y,int b,int n,const float* tab,const uint8_t* grp,const uint8_t* tmp,float lam,const float* price,TcqTail& t){
    const int s0=tcq_slot(0); double P=0.0, pm=1.0e300, d1=0.0, d2=0.0;
    if(price) for(int i=b;i<n;++i) t.lp[i-b]=lam*price[i]; else for(int i=b;i<n;++i) t.lp[i-b]=lam;   // as the recursion: lambda times the price, in float
    for(int i=n-1;i>=b;--i){
        const int rb=int(tmp[i])*Model::NG+int(grp[i]); const float u=y[i], u2=u*u, lp=t.lp[i-b];
        t.z0[i-b]=tcq_fmadd(lp,tcq_ft(tab,rb,0,0)[s0],u2); t.z1[i-b]=tcq_fmadd(lp,tcq_ft(tab,rb,1,0)[s0],u2);
        const double ld=double(lp), uu=double(u)*double(u), zs=ld*double(tab[TCQ_ZS+rb])+uu, a=1.0-std::fabs(double(u)), nz=a*a+ld*double(tab[TCQ_NZ+rb]);
        pm=std::min(pm,nz-zs-d1-d2); P+=zs;
        d2=d1; d1=ld*(double(tab[TCQ_ZS+rb])-double(tab[TCQ_ZA+rb]));
    }
    t.P=P; t.pmin=pm; t.d0=d1; t.d1=d2;
}
// cf: chain costs after the tail by state (pure lanes only, the others infinite); c0: lane costs at the entry by state;
// pure: bit s = state s is pure. True: the search ends in the chain of state `st` (state after the tail).
static inline bool tcq_tail_wins(const float* cf,const float* c0,unsigned pure,const TcqTail& t,int L,int& st){
    st=0; for(int s=1;s<8;++s) st=cf[s]<cf[st]?s:st;
    const double c=double(cf[st]); if(!(c<1.0e30)) return false;
    double call=1.0e300, cimp=1.0e300;
    for(int s=0;s<8;++s){ const double v=double(c0[s]); if(!(v<1.0e30)) continue; call=std::min(call,v); if(!((pure>>s)&1u)) cimp=std::min(cimp,v); }
    const double B=call+t.P+t.pmin, marg=(std::max(B,c)+1.0)*double(L+16)*2.4e-7;   // 4 x the worst rounding of L float additions
    return c+marg<B && c+marg<cimp+t.P-t.d0-t.d1;
}

// Entropy-constrained TCQ: Viterbi over the eight states minimising  e^2 + lambda * R,  R = exact code length of
// the index under the current adaptive model (survivor-path neighbourhood, sign included). T.801 leaves the
// encoder's search open (D.3 is informative); the decoder only follows the state machine.
// pos[i] = index of coordinate i inside its coding tile (neighbourhood resets).
// Scalar search: the reference of the vector searches (same bits in a build with the same floating-point contraction)
// and the search of builds without a vector version. No resume. LXVOXEL_TCQ_SCALAR selects it in every build.
struct TcqTraceScalar { int32_t val[TCQ_MAXN][8]; uint8_t from[TCQ_MAXN][8]; };
inline void tcq_quantize_scalar(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTraceScalar& tr,const float* price){
    const float* const eta=g_tcq_eta;
    constexpr float INF=std::numeric_limits<float>::infinity();
    constexpr int PE[8]={0,2,5,7,1,3,4,6}, PO[8]={1,3,4,6,0,2,5,7};   // parent of a state through an even | odd index
    const float* x=tab+TCQ_SGN;
    float cost[8]; int32_t a1[8]={},a2[8]={}; for(int s=0;s<8;++s) cost[s]=s?INF:0.f;
    TcqCand c;
    for(int i=0;i<n;++i){
        const float u=y[i], lp=lam*(price?price[i]:1.f);
        j2k_cands(u,lp,eta?eta[i]:0.f,x,c);
        const int rb=int(tmp[i])*Model::NG+int(grp[i]);
        float JE[8],JO[8]; int32_t VE[8],VO[8];
        for(int st=0;st<8;++st){
            const int a=j2k_set(st), sl=tcq_slot(nb_bucket((pos[i]>0)*a1[st]+(pos[i]>1)*a2[st]));
            const float je=tcq_fmadd(lp,tcq_ft(tab,rb,a,c.j[a][0])[sl],c.D[a][0]);
            const float jz=tcq_fmadd(lp,tcq_ft(tab,rb,a,0)[sl],c.D[a][1]);
            const float jo=tcq_fmadd(lp,tcq_ft(tab,rb,a,c.j[a][2])[sl],c.D[a][2]);
            const bool z=jz<je;
            JE[st]=cost[st]+(z?jz:je); VE[st]=z?0:c.v[a][0];
            JO[st]=cost[st]+jo;        VO[st]=c.v[a][2];
        }
        float nc[8]; int32_t n1[8],n2[8];
        for(int ns=0;ns<8;++ns){
            const bool w=JO[PO[ns]]<JE[PE[ns]];
            const int sf=w?PO[ns]:PE[ns]; const int32_t v=w?VO[sf]:VE[sf];
            nc[ns]=w?JO[sf]:JE[sf]; tr.val[i][ns]=v; tr.from[i][ns]=uint8_t(sf); n1[ns]=std::abs(v); n2[ns]=a1[sf];
        }
        for(int s=0;s<8;++s){ cost[s]=nc[s]; a1[s]=n1[s]; a2[s]=n2[s]; }
    }
    int st=0; for(int s=1;s<8;++s) st=cost[s]<cost[st]?s:st;
    for(int i=n-1;i>=0;--i){ out[i]=tr.val[i][st]; st=tr.from[i][st]; }
}
#if defined(__AVX2__) && !defined(LXVOXEL_TCQ_SCALAR)
// Vector search (AVX2), same result as the scalar search bit for bit. Everything that does not depend on the
// trellis state is computed ahead of the Viterbi recursion:
//   stage 1 (8 coefficients per vector, two blocks ahead, into a small ring): the candidates of both union quantisers
//   stage 2 (per coefficient, 8 neighbourhood slots per vector, in registers): the cost of the even and of the odd
//           branch for every slot and the level word that goes with it
// The recursion (lane = trellis state) looks these rows up by the slot of each state.
// The trace keeps per coefficient the candidate levels, one word per lane and one decision byte, and the path cost
// at every 8th coefficient. A later run whose inputs agree on the prefix [0, start) resumes at the last multiple of
// 8 at or below `start` with identical results (the forward recursion depends only on the prefix).
struct TcqTrace {
    static constexpr int N=TCQ_MAXN, R=32;
    // stage 1 ring (index i & 31), by candidate c = 2 * set + (0 even branch | 1 odd branch).
    // sA = min(|level|, 16) + 256 * (c & 1); sPk = first table row of the context + 3 bits per candidate (column)
    alignas(32) float sLp[R], sDz[R], sD[4][R];
    alignas(32) int32_t sPk[R], sA[4][R], sAo2[R][2], sAom2[R][2], sM1[R], sM2[R];
    alignas(32) float py[8], pp[8], pe[8]; alignas(16) uint8_t pg[8], pt[8], pq[8];   // padded inputs of the last block
    // kept for the back trace and for resuming
    alignas(32) int32_t sV[4][N+16];     // levels of the candidates
    alignas(32) int32_t a1[N+1][8];      // word (as sA) of the level before coefficient i on the path of each lane
    alignas(32) float cost[N/8+2][8];    // path cost before every 8th coefficient
    uint8_t wb[N+8];                     // per lane: the odd branch won
    int filled=0;                        // the forward trace of the last run is valid up to here (a cut tail ends it early)
    TcqTail tail;
};
struct TcqIn { const float* y; const float* price; const float* eta; const uint8_t* grp; const uint8_t* tmp; const uint8_t* pos; float lam; int n; __m256 xz[2]; };
static inline __m256 tcq_fmadd8(__m256 a,__m256 b,__m256 c){
#if defined(__FMA__)
    return _mm256_fmadd_ps(a,b,c);
#else
    return _mm256_add_ps(_mm256_mul_ps(a,b),c);
#endif
}
static inline __m256 tcq_fnmadd8(__m256 a,__m256 b,__m256 c){
#if defined(__FMA__)
    return _mm256_fnmadd_ps(a,b,c);
#else
    return _mm256_sub_ps(c,_mm256_mul_ps(a,b));
#endif
}
static inline __m256 tcq_tail8(__m256i m){   // bits of the escape tail: m >= NBIN ? 2*floor(log2(m-NBIN+1))+1 : 0
    const __m256i tl=_mm256_max_epi32(_mm256_sub_epi32(m,_mm256_set1_epi32(Model::NBIN-1)),_mm256_set1_epi32(1));
    const __m256i e=_mm256_srli_epi32(_mm256_castps_si256(_mm256_cvtepi32_ps(tl)),23);   // 127 + floor(log2)
    return _mm256_and_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(m,_mm256_set1_epi32(Model::NBIN-1))),_mm256_cvtepi32_ps(_mm256_sub_epi32(_mm256_add_epi32(e,e),_mm256_set1_epi32(253))));
}
// Stage 1: candidates of the coefficients [b, b+8), b a multiple of 8 (same arithmetic as j2k_cands), into the ring.
// The last coefficient of the segment gets full masks (its successor is unknown). Two short cuts that do not change
// a bit: without eta the distortion is d*d, and while every |u| of the block is below 8.5 no candidate reaches the
// escape tail. part 0..3 computes candidate c = part (the recursion calls one part every second coefficient, so
// that the candidates of a later block are computed in the shadow of the dependency chain); part -1 does everything.
// Inlined on purpose: a call inside the recursion would spill its vector registers.
static LX_FORCEINLINE void tcq_stage1(TcqTrace& w,const TcqIn& in,int b,int part){
    const int left=in.n-b; const bool pad=left<9;
    if(pad && part<=0){
        for(int k=0;k<8;++k){ const int si=b+(k<left?k:left-1);
            w.py[k]=in.y[si]; w.pp[k]=in.price?in.price[si]:1.f; w.pe[k]=in.eta?in.eta[si]:0.f;
            w.pg[k]=in.grp[si]; w.pt[k]=in.tmp[si]; w.pq[k]=k<left-1?in.pos[si+1]:uint8_t(255); }
    }
    const float* const py=pad?w.py:in.y+b; const float* const pp=in.price?(pad?w.pp:in.price+b):nullptr;
    const float* const pe=in.eta?(pad?w.pe:in.eta+b):nullptr;
    const int rg=b&(TcqTrace::R-1);
    const __m256 u=_mm256_loadu_ps(py), one=_mm256_set1_ps(1.f), half=_mm256_set1_ps(0.5f), four=_mm256_set1_ps(4.f), sgn=_mm256_set1_ps(-0.f);
    const __m256i zi=_mm256_setzero_si256(), i1=_mm256_set1_epi32(1), NBv=_mm256_set1_epi32(Model::NBIN), c16=_mm256_set1_epi32(16);
    const bool plain=!pe;
    const bool tail=_mm256_movemask_ps(_mm256_cmp_ps(_mm256_andnot_ps(sgn,u),_mm256_set1_ps(8.5f),_CMP_GE_OQ))!=0;
    const __m256 et=pe?_mm256_loadu_ps(pe):_mm256_setzero_ps();
    __m256 lp; __m256i pk;
    if(part<=0){
        const uint8_t* const pg=pad?w.pg:in.grp+b; const uint8_t* const pt=pad?w.pt:in.tmp+b; const uint8_t* const pq=pad?w.pq:in.pos+b+1;
        lp=pp?_mm256_mul_ps(_mm256_set1_ps(in.lam),_mm256_loadu_ps(pp)):_mm256_set1_ps(in.lam);
        _mm256_store_ps(w.sLp+rg,lp); _mm256_store_ps(w.sDz+rg,_mm256_mul_ps(u,u));
        // first row of the coefficient's context in the 8-slot table: (temporal*NG + group) * 2 * TCQ_W
        pk=_mm256_madd_epi16(_mm256_or_si256(_mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)pg)),_mm256_slli_epi32(_mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)pt)),16)),
                             _mm256_set1_epi32(((Model::NG*2*TCQ_W)<<16)|(2*TCQ_W)));
        const __m256i p1=_mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)pq));
        _mm256_store_si256((__m256i*)(w.sM1+rg),_mm256_cmpgt_epi32(p1,zi)); _mm256_store_si256((__m256i*)(w.sM2+rg),_mm256_cmpgt_epi32(p1,i1));
    } else { lp=_mm256_load_ps(w.sLp+rg); pk=_mm256_load_si256((const __m256i*)(w.sPk+rg)); }
    for(int a=0;a<2;++a){
        if(part>=0 && (part>>1)!=a) continue;
        const __m256 ua=a?_mm256_xor_ps(u,sgn):u, uq=_mm256_mul_ps(ua,_mm256_set1_ps(0.25f));   // A1(u) = -A0(-u)
        for(int p=0;p<2;++p){
            if(part>=0 && (part&1)!=p) continue;
            const int c=2*a+p;
            const __m256 l=p==0?_mm256_blendv_ps(_mm256_mul_ps(_mm256_floor_ps(_mm256_add_ps(uq,half)),four),
                                                 tcq_fmadd8(_mm256_ceil_ps(_mm256_sub_ps(uq,_mm256_set1_ps(0.25f))),four,_mm256_set1_ps(-1.f)),_mm256_cmp_ps(ua,_mm256_set1_ps(1.5f),_CMP_GT_OQ))
                                :_mm256_blendv_ps(tcq_fmadd8(_mm256_floor_ps(uq),four,_mm256_set1_ps(2.f)),
                                                 tcq_fmadd8(_mm256_ceil_ps(_mm256_sub_ps(uq,_mm256_set1_ps(0.75f))),four,one),_mm256_cmp_ps(ua,_mm256_set1_ps(-0.5f),_CMP_GE_OQ));
            const __m256 vf=a?_mm256_xor_ps(l,sgn):l;
            const __m256i v=_mm256_cvttps_epi32(vf);
            const __m256i outer=a?_mm256_cmpgt_epi32(zi,v):_mm256_cmpgt_epi32(v,zi);             // the side on which |index| = (|level|+1)/2
            const __m256i m=_mm256_srli_epi32(_mm256_sub_epi32(_mm256_abs_epi32(v),outer),1);
            const __m256i neg=a?_mm256_xor_si256(outer,_mm256_cmpeq_epi32(m,i1)):_mm256_cmpgt_epi32(zi,v);   // coded sign (A1 negation)
            __m256 bits=_mm256_permutevar8x32_ps(in.xz[a],_mm256_sub_epi32(_mm256_slli_epi32(_mm256_min_epi32(m,_mm256_set1_epi32(3)),1),neg));
            if(tail) bits=_mm256_add_ps(tcq_tail8(m),bits);
            const __m256 d=_mm256_sub_ps(u,vf);
            const __m256 dist=plain?_mm256_mul_ps(d,d):tcq_fnmadd8(_mm256_mul_ps(et,vf),vf,_mm256_mul_ps(d,d));
            _mm256_storeu_si256((__m256i*)(w.sV[c]+b),v); _mm256_store_ps(w.sD[c]+rg,tcq_fmadd8(lp,bits,dist));
            _mm256_store_si256((__m256i*)(w.sA[c]+rg),_mm256_or_si256(_mm256_min_epi32(_mm256_abs_epi32(v),c16),_mm256_set1_epi32(p<<8)));
            pk=_mm256_or_si256(pk,_mm256_slli_epi32(_mm256_min_epi32(m,NBv),9+3*c));
        }
    }
    if(part<0 || part==3){
        // odd-branch words of both sets side by side (and the same with the mask of the next position), for one broadcast
        const __m256i a0=_mm256_load_si256((const __m256i*)(w.sA[1]+rg)), a1=_mm256_load_si256((const __m256i*)(w.sA[3]+rg)), m1=_mm256_load_si256((const __m256i*)(w.sM1+rg));
        const __m256i lo=_mm256_unpacklo_epi32(a0,a1), hi=_mm256_unpackhi_epi32(a0,a1);
        const __m256i q0=_mm256_permute2x128_si256(lo,hi,0x20), q1=_mm256_permute2x128_si256(lo,hi,0x31);
        const __m256i lm=_mm256_unpacklo_epi32(m1,m1), hm=_mm256_unpackhi_epi32(m1,m1);
        _mm256_store_si256((__m256i*)w.sAo2[rg],q0); _mm256_store_si256((__m256i*)w.sAo2[rg+4],q1);
        _mm256_store_si256((__m256i*)w.sAom2[rg],_mm256_and_si256(q0,_mm256_permute2x128_si256(lm,hm,0x20)));
        _mm256_store_si256((__m256i*)w.sAom2[rg+4],_mm256_and_si256(q1,_mm256_permute2x128_si256(lm,hm,0x31)));
    }
    _mm256_store_si256((__m256i*)(w.sPk+rg),pk);
}
static LX_NOINLINE_FN void tcq_stage1_all(TcqTrace& w,const TcqIn& in,int b){ tcq_stage1(w,in,b,-1); }
constexpr uint8_t J2K_PE[8]={0,2,5,7,1,3,4,6}, J2K_PO[8]={1,3,4,6,0,2,5,7};   // parent of a state through an even | odd index
// decision byte -> the parents times 8, one byte each (the back trace chain is one shift and one mask)
struct TcqParents { uint64_t t[256];
    TcqParents(){ for(int m=0;m<256;++m){ uint64_t v=0; for(int l=0;l<8;++l) v|=uint64_t(8*(((m>>l)&1)?J2K_PO[l]:J2K_PE[l]))<<(8*l); t[m]=v; } } };
inline const TcqParents& tcq_parents(){ static const TcqParents p; return p; }
// Lane = trellis state (lanes 2,3,6,7 use A1). Next state ns takes the even branch of PE[ns] or the odd branch of
// PO[ns]. Per coefficient: the cost rows of the two sets over the 8 slots (stage 2), their look-up by the slot of
// every state (one permute per row), the butterfly, and the slot of the next coefficient for both branches.
// Slot of the next coefficient from s = sum of two magnitudes clamped to 16: one byte shuffle. The table holds
// NNB-1-bucket for s <= 15; s >= 16 sets bit 7 of the index byte and gives slot 0 (the last bucket). The upper bytes
// of the words (kind of the candidate) get bit 7 as well and give 0.
// One run of the search (one segment of one channel). eta: see g_tcq_eta.
struct TcqJob { const float* y; int n; int32_t* out; const uint8_t* grp; const uint8_t* tmp; const uint8_t* pos; float lam; TcqTrace* w; int start; const float* price; const float* eta; };
// The runs of a segment (its two channels) on the same rate table, one after the other. Stepping two runs
// alternately in one loop was measured in v0.64.3 and is 3..5 % slower: the recursion is bound by throughput, not
// by the length of its dependency chain.
inline void tcq_quantize_jobs(const float* tab,const TcqJob* jobs,int nj){
    static_assert(Model::NNB==6 && Model::NT*Model::NG*2*TCQ_W<512,"slot table, packed rows");
    struct Run { TcqIn in; TcqTrace* w; int32_t* out; int n, r, stop; };
    struct Reg { __m256 cost; __m256i a1, idx; };
    __m256 xz[2];
    { const float* x=tab+TCQ_SGN;   // sign costs by 2*min(|index|,3) + negative; |index| = 0 costs nothing
      for(int a=0;a<2;++a) xz[a]=_mm256_setr_ps(0.f,0.f,x[6*a],x[6*a+1],x[6*a+2],x[6*a+3],x[6*a+4],x[6*a+5]); }
    const float* const ft=tab+TCQ_FT;
    const __m256i PE=_mm256_setr_epi32(0,2,5,7,1,3,4,6), PO=_mm256_setr_epi32(1,3,4,6,0,2,5,7);
    const __m256i LUT=_mm256_broadcastsi128_si256(_mm_setr_epi8(5,4,3,3,2,2,2,2,1,1,1,1,1,1,1,1)), C=_mm256_set1_epi32(int(0x80808070u));
    const uint64_t* PW=tcq_parents().t;
    // start of a run: fresh, or resumed from the trace of the run before
    // Vector values go in and out of the lambdas by reference to a local Reg only: MinGW on Win64 does not align the
    // hidden stack copies of 32 byte values that are passed or returned by value (GCC bug 54412).
    const auto prepare=[&](const TcqJob& j,Run& q,Reg& g){
        TcqTrace& w=*j.w; const int n=j.n; const uint8_t* const pos=j.pos;
        q.in=TcqIn{j.y,j.price,j.eta,j.grp,j.tmp,j.pos,j.lam,n,{xz[0],xz[1]}}; q.w=j.w; q.out=j.out; q.n=n;
        g.cost=_mm256_blend_ps(_mm256_set1_ps(std::numeric_limits<float>::infinity()),_mm256_setzero_ps(),1); g.a1=_mm256_setzero_si256();
        alignas(32) int32_t t[8];
        for(int l=0;l<8;++l) t[l]=tcq_slot(0);
        const int r=j.start>0?(std::min(j.start,w.filled)&~7):0;
        if(r>0){
            g.cost=_mm256_load_ps(w.cost[r>>3]); g.a1=_mm256_load_si256((const __m256i*)w.a1[r]);
            if(r<n) for(int l=0;l<8;++l){ const int p=((w.wb[r-1]>>l)&1)?J2K_PO[l]:J2K_PE[l];
                t[l]=tcq_slot(nb_bucket((pos[r]>0)*(w.a1[r][l]&255)+(pos[r]>1)*(w.a1[r-1][p]&255))); }
        }
        g.idx=_mm256_load_si256((const __m256i*)t);
        for(int b=r;b<n && b<r+16;b+=8) tcq_stage1_all(w,q.in,b);
        q.r=r; q.stop=j.eta?n:tcq_tail_from(j.y,n,r);
    };
    // one coefficient of a run
    const auto step=[&](Run& q,__m256& cost,__m256i& a1,__m256i& idx,const int i) LX_LAMBDA_INLINE {
        TcqTrace& w=*q.w; const TcqIn& in=q.in; const int n=q.n;
        if((i&1)==0){
            const int b=(i&~7)+16;
            if(b<n) switch((i&7)>>1){
                case 0: tcq_stage1(w,in,b,0); break;
                case 1: tcq_stage1(w,in,b,1); break;
                case 2: tcq_stage1(w,in,b,2); break;
                default: tcq_stage1(w,in,b,3); break; }
            if((i&7)==0) _mm256_store_ps(w.cost[i>>3],cost);
        }
        _mm256_store_si256((__m256i*)w.a1[i],a1);
        const int g=i&(TcqTrace::R-1);
        const uint32_t pk=uint32_t(w.sPk[g]);
        const float* const z0=ft+size_t(pk&511u)*8; const float* const z1=z0+TCQ_W*8;
        const __m256 lp=_mm256_broadcast_ss(w.sLp+g), dz=_mm256_broadcast_ss(w.sDz+g);
        const __m256 je0=tcq_fmadd8(lp,_mm256_loadu_ps(z0+((pk>>9)&7u)*8),_mm256_broadcast_ss(w.sD[0]+g)), jz0=tcq_fmadd8(lp,_mm256_loadu_ps(z0),dz);
        const __m256 je1=tcq_fmadd8(lp,_mm256_loadu_ps(z1+((pk>>15)&7u)*8),_mm256_broadcast_ss(w.sD[2]+g)), jz1=tcq_fmadd8(lp,_mm256_loadu_ps(z1),dz);
        const __m256 jo0=tcq_fmadd8(lp,_mm256_loadu_ps(z0+((pk>>12)&7u)*8),_mm256_broadcast_ss(w.sD[1]+g));
        const __m256 jo1=tcq_fmadd8(lp,_mm256_loadu_ps(z1+((pk>>18)&7u)*8),_mm256_broadcast_ss(w.sD[3]+g));
        const __m256i ta0=_mm256_andnot_si256(_mm256_castps_si256(_mm256_cmp_ps(jz0,je0,_CMP_LT_OQ)),_mm256_set1_epi32(w.sA[0][g]));
        const __m256i ta1=_mm256_andnot_si256(_mm256_castps_si256(_mm256_cmp_ps(jz1,je1,_CMP_LT_OQ)),_mm256_set1_epi32(w.sA[2][g]));
        const __m256 jE=_mm256_blend_ps(_mm256_permutevar8x32_ps(_mm256_min_ps(jz0,je0),idx),_mm256_permutevar8x32_ps(_mm256_min_ps(jz1,je1),idx),0xCC);
        const __m256 jO=_mm256_blend_ps(_mm256_permutevar8x32_ps(jo0,idx),_mm256_permutevar8x32_ps(jo1,idx),0xCC);
        const __m256i aE=_mm256_blend_epi32(_mm256_permutevar8x32_epi32(ta0,idx),_mm256_permutevar8x32_epi32(ta1,idx),0xCC);
        // child layout: lane ns; the set of PO[ns] is ns & 1
        const __m256i aEp=_mm256_permutevar8x32_epi32(aE,PE);
        const __m256i aOp=_mm256_set1_epi64x(*(const long long*)w.sAo2[g]), aOm=_mm256_set1_epi64x(*(const long long*)w.sAom2[g]);
        const __m256i am=_mm256_and_si256(a1,_mm256_set1_epi32(w.sM2[g]));
        const __m256i ibE=_mm256_shuffle_epi8(LUT,_mm256_adds_epu8(_mm256_add_epi32(_mm256_and_si256(aEp,_mm256_set1_epi32(w.sM1[g])),_mm256_permutevar8x32_epi32(am,PE)),C));
        const __m256i ibO=_mm256_shuffle_epi8(LUT,_mm256_adds_epu8(_mm256_add_epi32(aOm,_mm256_permutevar8x32_epi32(am,PO)),C));
        const __m256 A=_mm256_permutevar8x32_ps(_mm256_add_ps(cost,jE),PE), B=_mm256_permutevar8x32_ps(_mm256_add_ps(cost,jO),PO);
        const __m256 wm=_mm256_cmp_ps(B,A,_CMP_LT_OQ); const __m256i wi=_mm256_castps_si256(wm);
        cost=_mm256_min_ps(B,A);
        idx=_mm256_blendv_epi8(ibE,ibO,wi); a1=_mm256_blendv_epi8(aEp,aOp,wi);
        w.wb[i]=uint8_t(_mm256_movemask_ps(wm));
    };
    const auto back=[&](Run& q,int m,unsigned st){   // levels of [0, m) on the path that ends in lane st before coefficient m
        TcqTrace& w=*q.w; int32_t* const out=q.out; uint64_t s8=uint64_t(st)*8u;
        for(int i=m-1;i>=0;--i){
            const uint32_t word=uint32_t(w.a1[i+1][s8>>3]); const uint64_t p8=(PW[w.wb[i]]>>s8)&0x38u;
            out[i]=w.sV[((p8>>4)&1u)*2+(word>>8)][i]&-int32_t((word&255u)!=0u); s8=p8;
        }
    };
    // the recursion stands before coefficient `stop`: try to cut the zero tail
    const auto tail=[&](Run& q,const TcqJob& j,const Reg& g)->bool{
        const __m256 cost=g.cost; const __m256i a1=g.a1, idx=g.idx;
        TcqTrace& w=*q.w; const int n=q.n, stop=q.stop; int32_t* const out=q.out;
        _mm256_store_si256((__m256i*)w.a1[stop],a1); _mm256_store_ps(w.cost[stop>>3],cost);
        TcqTail& tl=w.tail; tcq_tail_pre(j.y,stop,n,tab,j.grp,j.tmp,j.lam,j.price,tl);
        const __m256 pure=_mm256_castsi256_ps(_mm256_cmpeq_epi32(idx,_mm256_set1_epi32(tcq_slot(0))));
        __m256 ct=_mm256_blendv_ps(_mm256_set1_ps(std::numeric_limits<float>::infinity()),cost,pure);
        const int L=n-stop;
        for(int t=0;t<L;++t) ct=_mm256_permutevar8x32_ps(_mm256_add_ps(ct,_mm256_blend_ps(_mm256_broadcast_ss(tl.z0+t),_mm256_broadcast_ss(tl.z1+t),0xCC)),PE);
        alignas(32) float cf[8], c0[8]; _mm256_store_ps(cf,ct); _mm256_store_ps(c0,cost);
        int st;
#if defined(LXVOXEL_TCQ_TAILCHECK)
        ++tcq_tail_stat().tried;
#endif
        if(!tcq_tail_wins(cf,c0,unsigned(_mm256_movemask_ps(pure)),tl,L,st)) return false;
        for(int t=L%7;t>0;--t) st=TCQ_EVEN_PARENT[st];   // the lane the chain started in (lane = state)
        for(int i=stop;i<n;++i) out[i]=0;
        back(q,stop,unsigned(st)); w.filled=stop;
#if defined(LXVOXEL_TCQ_TAILCHECK)
        { std::unique_ptr<TcqTrace> chkp(new TcqTrace); int32_t ref[TCQ_MAXN]; TcqJob c=j; c.out=ref; c.w=chkp.get(); c.start=0;
          g_tcq_notail=true; tcq_quantize_jobs(tab,&c,1); g_tcq_notail=false;
          ++tcq_tail_stat().cut; tcq_tail_stat().coef+=uint64_t(L); if(std::memcmp(ref,out,sizeof(int32_t)*size_t(n))!=0){ ++tcq_tail_stat().bad; std::memcpy(out,ref,sizeof(int32_t)*size_t(n)); } }
#endif
        return true;
    };
    const auto finish=[&](Run& q,const Reg& g){
        const __m256 cost=g.cost; const __m256i a1=g.a1;
        TcqTrace& w=*q.w; const int n=q.n;
        _mm256_store_si256((__m256i*)w.a1[n],a1); if((n&7)==0) _mm256_store_ps(w.cost[n>>3],cost);
        alignas(32) float cf[8]; _mm256_store_ps(cf,cost);
        unsigned st=0; for(unsigned s=1;s<8;++s) st=cf[s]<cf[st]?s:st;
        back(q,n,st); w.filled=n;
    };
    for(int q=0;q<nj;++q){
        Run A; Reg g; prepare(jobs[q],A,g); __m256 c=g.cost; __m256i a=g.a1, x=g.idx;
        for(int i=A.r;i<A.stop;++i) step(A,c,a,x,i);
        if(A.stop<A.n){ g.cost=c; g.a1=a; g.idx=x; if(tail(A,jobs[q],g)) continue; for(int i=A.stop;i<A.n;++i) step(A,c,a,x,i); }
        g.cost=c; g.a1=a; finish(A,g);
    }
}
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& w,int start=0,const float* price=nullptr){
    const TcqJob j{y,n,out,grp,tmp,pos,lam,&w,start,price,g_tcq_eta};
    tcq_quantize_jobs(tab,&j,1);
}
#elif (defined(__SSE4_1__) || defined(LXVOXEL_TCQ_NEON)) && !defined(LXVOXEL_TCQ_SCALAR)
// Vector search with 4 lanes per vector (SSE4.1 or AArch64 NEON), same result as the scalar search bit for bit. The plan is the one of the
// AVX2 search with two changes. The eight states sit in two vectors, ordered by union quantiser:
//     X = states 0,1,4,5 (A0)      Y = states 2,3,6,7 (A1)      lane l = 0..7 counts X, then Y
// so that a vector needs the table rows of one quantiser only, and the butterfly is two interleaves:
//     X' = even branch of lanes (0,4,1,5) | odd branch of lanes (1,5,0,4)
//     Y' = even branch of lanes (3,7,2,6) | odd branch of lanes (2,6,3,7)
// And the look-up by neighbourhood slot comes first: the three table rows of a coefficient are read at the slot of
// every lane with byte shuffles (a row of 6 slots is a 24-byte table), then the costs are computed per lane.
// A level word is min(|level|,16) in each of its four bytes, so the sum of two words is the shuffle index of the
// next slot in every byte. The vector operations are the small set q4 below, once for SSE4.1 and once for NEON;
// the search itself is written once. On NEON the multiply-adds are fused, as in the scalar search of that build.
namespace q4 {
#if defined(__SSE4_1__)
typedef __m128 F; typedef __m128i I;
static inline F f_load(const float* p){ return _mm_load_ps(p); }
static inline F f_loadu(const float* p){ return _mm_loadu_ps(p); }
static inline void f_store(float* p,F v){ _mm_store_ps(p,v); }
static inline F f_set1(float x){ return _mm_set1_ps(x); }
static inline F f_dup(const float* p){ return _mm_set1_ps(*p); }
static inline F f_add(F a,F b){ return _mm_add_ps(a,b); }
static inline F f_sub(F a,F b){ return _mm_sub_ps(a,b); }
static inline F f_mul(F a,F b){ return _mm_mul_ps(a,b); }
static inline F f_madd(F a,F b,F c){ return _mm_add_ps(_mm_mul_ps(a,b),c); }    // a*b + c, as tcq_fmadd of this build
static inline F f_nmadd(F a,F b,F c){ return _mm_sub_ps(c,_mm_mul_ps(a,b)); }   // c - a*b, as tcq_fnmadd
static inline F f_min(F a,F b){ return _mm_min_ps(a,b); }                       // a < b ? a : b
static inline I f_lt(F a,F b){ return _mm_castps_si128(_mm_cmplt_ps(a,b)); }     // all ones where a < b
static inline I f_gt(F a,F b){ return _mm_castps_si128(_mm_cmpgt_ps(a,b)); }
static inline I f_ge(F a,F b){ return _mm_castps_si128(_mm_cmpge_ps(a,b)); }
static inline F f_floor(F a){ return _mm_floor_ps(a); }
static inline F f_ceil(F a){ return _mm_ceil_ps(a); }
static inline F f_neg(F a){ return _mm_xor_ps(a,_mm_set1_ps(-0.f)); }
static inline F f_abs(F a){ return _mm_andnot_ps(_mm_set1_ps(-0.f),a); }
static inline F f_sel(I m,F t,F e){ return _mm_blendv_ps(e,t,_mm_castsi128_ps(m)); }   // m ? t : e
static inline F f_mask(I m,F a){ return _mm_and_ps(_mm_castsi128_ps(m),a); }
static inline F f_zip_lo(F a,F b){ return _mm_unpacklo_ps(a,b); }               // a0 b0 a1 b1
static inline F f_zip_hi(F a,F b){ return _mm_unpackhi_ps(a,b); }               // a2 b2 a3 b3
static inline F f_swap(F a){ return _mm_shuffle_ps(a,a,0x4E); }                 // a2 a3 a0 a1
static inline I f_bits(F a){ return _mm_castps_si128(a); }
static inline F i_bits(I a){ return _mm_castsi128_ps(a); }
static inline I f_trunc(F a){ return _mm_cvttps_epi32(a); }
static inline F i_float(I a){ return _mm_cvtepi32_ps(a); }
static inline I i_load(const int32_t* p){ return _mm_load_si128((const __m128i*)p); }
static inline void i_store(int32_t* p,I v){ _mm_store_si128((__m128i*)p,v); }
static inline void i_storeu(int32_t* p,I v){ _mm_storeu_si128((__m128i*)p,v); }
static inline I i_set1(int32_t x){ return _mm_set1_epi32(x); }
static inline I i_zero(){ return _mm_setzero_si128(); }
static inline I i_dup(const int32_t* p){ return _mm_set1_epi32(*p); }
static inline I i_dup2(const int32_t* p){ return _mm_shuffle_epi32(_mm_loadl_epi64((const __m128i*)p),0x44); }   // p0 p1 p0 p1
static inline I i_u8x4(const uint8_t* p){ int32_t v; std::memcpy(&v,p,4); return _mm_cvtepu8_epi32(_mm_cvtsi32_si128(v)); }
static inline I i_and(I a,I b){ return _mm_and_si128(a,b); }
static inline I i_or(I a,I b){ return _mm_or_si128(a,b); }
static inline I i_xor(I a,I b){ return _mm_xor_si128(a,b); }
static inline I i_andnot(I m,I a){ return _mm_andnot_si128(m,a); }              // ~m & a
static inline I i_add(I a,I b){ return _mm_add_epi32(a,b); }
static inline I i_sub(I a,I b){ return _mm_sub_epi32(a,b); }
static inline I i_lin2(I a,I b,int ca,int cb){ return _mm_madd_epi16(_mm_or_si128(a,_mm_slli_epi32(b,16)),_mm_set1_epi32((cb<<16)|ca)); }   // a*ca + b*cb, all below 2^15
static inline I i_abs(I a){ return _mm_abs_epi32(a); }
static inline I i_min(I a,I b){ return _mm_min_epi32(a,b); }
static inline I i_max(I a,I b){ return _mm_max_epi32(a,b); }
static inline I i_gt(I a,I b){ return _mm_cmpgt_epi32(a,b); }
static inline I i_eq(I a,I b){ return _mm_cmpeq_epi32(a,b); }
static inline I i_sll(I a,int n){ return _mm_slli_epi32(a,n); }
static inline I i_srl(I a,int n){ return _mm_srli_epi32(a,n); }
static inline I i_sel(I m,I t,I e){ return _mm_castps_si128(_mm_blendv_ps(_mm_castsi128_ps(e),_mm_castsi128_ps(t),_mm_castsi128_ps(m))); }   // m ? t : e, m all ones or zero per lane
static inline I i_zip_lo(I a,I b){ return _mm_unpacklo_epi32(a,b); }
static inline I i_zip_hi(I a,I b){ return _mm_unpackhi_epi32(a,b); }
static inline I i_swap(I a){ return _mm_shuffle_epi32(a,0x4E); }
static inline int i_mask4(I m){ return _mm_movemask_ps(_mm_castsi128_ps(m)); }  // bit l = lane l is all ones
static inline int i_mask8(I a,I b){ return _mm_movemask_ps(_mm_castsi128_ps(a))|(_mm_movemask_ps(_mm_castsi128_ps(b))<<4); }   // lanes of a, then of b
static inline I b_add(I a,I b){ return _mm_add_epi8(a,b); }
static inline I b_lut16(const uint8_t* t){ return _mm_loadu_si128((const __m128i*)t); }
static inline I b_rep(I a){ return _mm_shuffle_epi8(a,_mm_setr_epi8(0,0,0,0,4,4,4,4,8,8,8,8,12,12,12,12)); }   // byte 0 of each lane into its four bytes
// look-up of 32-bit entries in an aligned table of 4: idx holds 4*entry + (0,1,2,3) per lane
static inline I b_tbl4(const void* p,I idx){ return _mm_shuffle_epi8(_mm_load_si128((const __m128i*)p),idx); }
// byte look-up in a table of 16: index 0..15 gives the entry, 16..127 gives 0
static inline I b_tbl16(I table,I idx){ return _mm_shuffle_epi8(table,_mm_adds_epu8(idx,_mm_set1_epi8(0x70))); }
// byte look-up in a table of 32 (two aligned halves in memory), index 0..31; the index is prepared once per vector
struct Ctl { I lo, hi; };
static inline Ctl b_ctl(I idx){ return Ctl{_mm_adds_epu8(idx,_mm_set1_epi8(0x70)),_mm_sub_epi8(idx,_mm_set1_epi8(16))}; }
static inline I b_tbl32(const void* p,const Ctl& k){
    return _mm_or_si128(_mm_shuffle_epi8(_mm_load_si128((const __m128i*)p),k.lo),_mm_shuffle_epi8(_mm_load_si128((const __m128i*)p+1),k.hi));
}
#else
// AArch64 NEON. I is int32x4_t; a comparison gives all ones or zero per lane.
typedef float32x4_t F; typedef int32x4_t I;
static inline uint32x4_t n_u32(I a){ return vreinterpretq_u32_s32(a); }
static inline uint8x16_t n_u8(I a){ return vreinterpretq_u8_s32(a); }
static inline I n_i(uint32x4_t a){ return vreinterpretq_s32_u32(a); }
static inline I n_ib(uint8x16_t a){ return vreinterpretq_s32_u8(a); }
static inline F f_load(const float* p){ return vld1q_f32(p); }
static inline F f_loadu(const float* p){ return vld1q_f32(p); }
static inline void f_store(float* p,F v){ vst1q_f32(p,v); }
static inline F f_set1(float x){ return vdupq_n_f32(x); }
static inline F f_dup(const float* p){ return vld1q_dup_f32(p); }
static inline F f_add(F a,F b){ return vaddq_f32(a,b); }
static inline F f_sub(F a,F b){ return vsubq_f32(a,b); }
static inline F f_mul(F a,F b){ return vmulq_f32(a,b); }
static inline F f_madd(F a,F b,F c){ return vfmaq_f32(c,a,b); }                 // a*b + c fused, as tcq_fmadd of this build
static inline F f_nmadd(F a,F b,F c){ return vfmsq_f32(c,a,b); }                // c - a*b fused, as tcq_fnmadd
static inline F f_min(F a,F b){ return vminq_f32(a,b); }                        // no NaN in the search; the sign of a zero decides nothing
static inline I f_lt(F a,F b){ return n_i(vcltq_f32(a,b)); }
static inline I f_gt(F a,F b){ return n_i(vcgtq_f32(a,b)); }
static inline I f_ge(F a,F b){ return n_i(vcgeq_f32(a,b)); }
static inline F f_floor(F a){ return vrndmq_f32(a); }
static inline F f_ceil(F a){ return vrndpq_f32(a); }
static inline F f_neg(F a){ return vnegq_f32(a); }
static inline F f_abs(F a){ return vabsq_f32(a); }
static inline F f_sel(I m,F t,F e){ return vbslq_f32(n_u32(m),t,e); }
static inline F f_mask(I m,F a){ return vreinterpretq_f32_s32(vandq_s32(m,vreinterpretq_s32_f32(a))); }
static inline F f_zip_lo(F a,F b){ return vzip1q_f32(a,b); }
static inline F f_zip_hi(F a,F b){ return vzip2q_f32(a,b); }
static inline F f_swap(F a){ return vextq_f32(a,a,2); }
static inline I f_bits(F a){ return vreinterpretq_s32_f32(a); }
static inline F i_bits(I a){ return vreinterpretq_f32_s32(a); }
static inline I f_trunc(F a){ return vcvtq_s32_f32(a); }
static inline F i_float(I a){ return vcvtq_f32_s32(a); }
static inline I i_load(const int32_t* p){ return vld1q_s32(p); }
static inline void i_store(int32_t* p,I v){ vst1q_s32(p,v); }
static inline void i_storeu(int32_t* p,I v){ vst1q_s32(p,v); }
static inline I i_set1(int32_t x){ return vdupq_n_s32(x); }
static inline I i_zero(){ return vdupq_n_s32(0); }
static inline I i_dup(const int32_t* p){ return vld1q_dup_s32(p); }
static inline I i_dup2(const int32_t* p){ const int32x2_t h=vld1_s32(p); return vcombine_s32(h,h); }
static inline I i_u8x4(const uint8_t* p){ uint32_t v; std::memcpy(&v,p,4); return n_i(vmovl_u16(vget_low_u16(vmovl_u8(vcreate_u8(uint64_t(v)))))); }
static inline I i_and(I a,I b){ return vandq_s32(a,b); }
static inline I i_or(I a,I b){ return vorrq_s32(a,b); }
static inline I i_xor(I a,I b){ return veorq_s32(a,b); }
static inline I i_andnot(I m,I a){ return vbicq_s32(a,m); }
static inline I i_add(I a,I b){ return vaddq_s32(a,b); }
static inline I i_sub(I a,I b){ return vsubq_s32(a,b); }
static inline I i_lin2(I a,I b,int ca,int cb){ return vmlaq_n_s32(vmulq_n_s32(a,ca),b,cb); }
static inline I i_abs(I a){ return vabsq_s32(a); }
static inline I i_min(I a,I b){ return vminq_s32(a,b); }
static inline I i_max(I a,I b){ return vmaxq_s32(a,b); }
static inline I i_gt(I a,I b){ return n_i(vcgtq_s32(a,b)); }
static inline I i_eq(I a,I b){ return n_i(vceqq_s32(a,b)); }
static inline I i_sll(I a,int n){ return vshlq_s32(a,vdupq_n_s32(n)); }
static inline I i_srl(I a,int n){ return n_i(vshlq_u32(n_u32(a),vdupq_n_s32(-n))); }
static inline I i_sel(I m,I t,I e){ return vbslq_s32(n_u32(m),t,e); }
static inline I i_zip_lo(I a,I b){ return vzip1q_s32(a,b); }
static inline I i_zip_hi(I a,I b){ return vzip2q_s32(a,b); }
static inline I i_swap(I a){ return vextq_s32(a,a,2); }
static inline int i_mask4(I m){ static const uint32_t k[4]={1u,2u,4u,8u}; return int(vaddvq_u32(vandq_u32(n_u32(m),vld1q_u32(k)))); }
static inline int i_mask8(I a,I b){ static const uint32_t k[8]={1u,2u,4u,8u,16u,32u,64u,128u};
    return int(vaddvq_u32(vorrq_u32(vandq_u32(n_u32(a),vld1q_u32(k)),vandq_u32(n_u32(b),vld1q_u32(k+4))))); }
static inline I b_add(I a,I b){ return n_ib(vaddq_u8(n_u8(a),n_u8(b))); }
static inline I b_lut16(const uint8_t* t){ return n_ib(vld1q_u8(t)); }
static inline I b_rep(I a){ static const uint8_t k[16]={0,0,0,0,4,4,4,4,8,8,8,8,12,12,12,12}; return n_ib(vqtbl1q_u8(n_u8(a),vld1q_u8(k))); }
static inline I b_tbl4(const void* p,I idx){ return n_ib(vqtbl1q_u8(vld1q_u8((const uint8_t*)p),n_u8(idx))); }
static inline I b_tbl16(I table,I idx){ return n_ib(vqtbl1q_u8(n_u8(table),n_u8(idx))); }   // an index of 16 and more gives 0
struct Ctl { I idx; };
static inline Ctl b_ctl(I idx){ return Ctl{idx}; }
static inline I b_tbl32(const void* p,const Ctl& k){
    uint8x16x2_t t; t.val[0]=vld1q_u8((const uint8_t*)p); t.val[1]=vld1q_u8((const uint8_t*)p+16);
    return n_ib(vqtbl2q_u8(t,n_u8(k.idx)));
}
#endif
}
struct TcqTrace {
    static constexpr int N=TCQ_MAXN, R=32;
    // stage 1 ring (index i & 31), by candidate c = 2 * set + (0 even branch | 1 odd branch).
    // sA = level word; sPk = first table row of the context + 3 bits per candidate (column)
    alignas(16) float sLp[R], sDz[R], sD[4][R];
    alignas(16) int32_t sPk[R], sA[4][R], sAo2[R][2], sAom2[R][2], sM1[R], sM2[R];
    alignas(16) float py[4], pp[4], pe[4]; uint8_t pg[4], pt[4], pq[4];   // padded inputs of the last block
    // kept for the back trace and for resuming
    alignas(16) int32_t sV[4][N+8];      // levels of the candidates
    alignas(16) int32_t a1[N+1][8];      // level word before coefficient i on the path of each lane
    alignas(16) float cost[N/8+2][8];    // path cost before every 8th coefficient
    uint8_t wb[N+8];                     // per lane: the odd branch won
    int filled=0;                        // the forward trace of the last run is valid up to here (a cut tail ends it early)
    TcqTail tail;
};
struct TcqIn { const float* y; const float* price; const float* eta; const uint8_t* grp; const uint8_t* tmp; const uint8_t* pos; float lam; int n; };
static inline q4::F tcq_tail4(q4::I m){   // bits of the escape tail: m >= NBIN ? 2*floor(log2(m-NBIN+1))+1 : 0
    using namespace q4;
    const I tl=i_max(i_sub(m,i_set1(Model::NBIN-1)),i_set1(1));
    const I e=i_srl(f_bits(i_float(tl)),23);   // 127 + floor(log2)
    return f_mask(i_gt(m,i_set1(Model::NBIN-1)),i_float(i_sub(i_add(e,e),i_set1(253))));
}
// Stage 1: candidates of the coefficients [b, b+4), b a multiple of 4 (same arithmetic as j2k_cands), into the ring.
// The last coefficient of the segment gets full masks (its successor is unknown). Two short cuts that do not change
// a bit: without eta the distortion is d*d, and while every |u| of the block is below 8.5 no candidate reaches the
// escape tail. xs = the sign costs as tables of 4 by min(|index|,3): [8*set] positive, [8*set+4] negative.
static LX_FORCEINLINE void tcq_stage1(TcqTrace& w,const TcqIn& in,const float* xs,int b){
    using namespace q4;
    const int left=in.n-b; const bool pad=left<5;
    if(pad){
        for(int k=0;k<4;++k){ const int si=b+(k<left?k:left-1);
            w.py[k]=in.y[si]; w.pp[k]=in.price?in.price[si]:1.f; w.pe[k]=in.eta?in.eta[si]:0.f;
            w.pg[k]=in.grp[si]; w.pt[k]=in.tmp[si]; w.pq[k]=k<left-1?in.pos[si+1]:uint8_t(255); }
    }
    const float* const py=pad?w.py:in.y+b; const float* const pp=in.price?(pad?w.pp:in.price+b):nullptr;
    const float* const pe=in.eta?(pad?w.pe:in.eta+b):nullptr;
    const uint8_t* const pg=pad?w.pg:in.grp+b; const uint8_t* const pt=pad?w.pt:in.tmp+b; const uint8_t* const pq=pad?w.pq:in.pos+b+1;
    const int rg=b&(TcqTrace::R-1);
    const F u=f_loadu(py), four=f_set1(4.f);
    const I zi=i_zero(), i1=i_set1(1), NBv=i_set1(Model::NBIN), c16=i_set1(16), ofs=i_set1(0x03020100);
    const bool plain=!pe;
    const bool tail=i_mask4(f_ge(f_abs(u),f_set1(8.5f)))!=0;
    const F et=pe?f_loadu(pe):f_set1(0.f);
    const F lp=pp?f_mul(f_set1(in.lam),f_loadu(pp)):f_set1(in.lam);
    f_store(w.sLp+rg,lp); f_store(w.sDz+rg,f_mul(u,u));
    // first row of the coefficient's context in the 8-slot table: (temporal*NG + group) * 2 * TCQ_W
    I pk=i_lin2(i_u8x4(pg),i_u8x4(pt),2*TCQ_W,Model::NG*2*TCQ_W);
    const I p1=i_u8x4(pq), m1=i_gt(p1,zi);
    i_store(w.sM1+rg,m1); i_store(w.sM2+rg,i_gt(p1,i1));
    I wo[2];
    for(int a=0;a<2;++a){
        const F ua=a?f_neg(u):u, uq=f_mul(ua,f_set1(0.25f));   // A1(u) = -A0(-u)
        for(int p=0;p<2;++p){
            const int c=2*a+p;
            const F l=p==0?f_sel(f_gt(ua,f_set1(1.5f)),f_madd(f_ceil(f_sub(uq,f_set1(0.25f))),four,f_set1(-1.f)),f_mul(f_floor(f_add(uq,f_set1(0.5f))),four))
                          :f_sel(f_ge(ua,f_set1(-0.5f)),f_madd(f_ceil(f_sub(uq,f_set1(0.75f))),four,f_set1(1.f)),f_madd(f_floor(uq),four,f_set1(2.f)));
            const F vf=a?f_neg(l):l;
            const I v=f_trunc(vf);
            const I outer=a?i_gt(zi,v):i_gt(v,zi);                                   // the side on which |index| = (|level|+1)/2
            const I m=i_srl(i_sub(i_abs(v),outer),1);
            const I neg=a?i_xor(outer,i_eq(m,i1)):i_gt(zi,v);                        // coded sign (A1 negation)
            const I si=i_add(b_rep(i_sll(i_min(m,i_set1(3)),2)),ofs);
            F bits=f_sel(neg,i_bits(b_tbl4(xs+8*a+4,si)),i_bits(b_tbl4(xs+8*a,si)));
            if(tail) bits=f_add(tcq_tail4(m),bits);
            const F d=f_sub(u,vf);
            const F dist=plain?f_mul(d,d):f_nmadd(f_mul(et,vf),vf,f_mul(d,d));
            const I word=b_rep(i_min(i_abs(v),c16));
            i_storeu(w.sV[c]+b,v); f_store(w.sD[c]+rg,f_madd(lp,bits,dist)); i_store(w.sA[c]+rg,word);
            pk=i_or(pk,i_sll(i_min(m,NBv),9+3*c));
            if(p) wo[a]=word;
        }
    }
    // odd-branch words of both sets side by side (and the same with the mask of the next position), for one broadcast
    const I q0=i_zip_lo(wo[0],wo[1]), q1=i_zip_hi(wo[0],wo[1]);
    i_store(w.sAo2[rg],q0); i_store(w.sAo2[rg+2],q1);
    i_store(w.sAom2[rg],i_and(q0,i_zip_lo(m1,m1))); i_store(w.sAom2[rg+2],i_and(q1,i_zip_hi(m1,m1)));
    i_store(w.sPk+rg,pk);
}
constexpr uint8_t Q4_PE[8]={0,4,1,5,3,7,2,6}, Q4_PO[8]={1,5,0,4,2,6,3,7};   // parent lane of a lane through an even | odd index
// decision byte -> the parent lanes times 8, one byte each (the back trace chain is one shift and one mask)
struct TcqParents { uint64_t t[256];
    TcqParents(){ for(int m=0;m<256;++m){ uint64_t v=0; for(int l=0;l<8;++l) v|=uint64_t(8*(((m>>l)&1)?Q4_PO[l]:Q4_PE[l]))<<(8*l); t[m]=v; } } };
inline const TcqParents& tcq_parents(){ static const TcqParents p; return p; }
// tab must be aligned to 16 bytes (its rows are shuffle tables).
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& w,int start=0,const float* price=nullptr){
    using namespace q4;
    static_assert(Model::NNB==6 && Model::NT*Model::NG*2*TCQ_W<512 && TCQ_FT%4==0,"slot table, packed rows");
    const TcqIn in{y,price,g_tcq_eta,grp,tmp,pos,lam,n};
    alignas(16) float xs[16];
    { const float* x=tab+TCQ_SGN;   // |index| = 0 costs nothing
      for(int a=0;a<2;++a){ xs[8*a]=xs[8*a+4]=0.f; for(int k=0;k<3;++k){ xs[8*a+1+k]=x[6*a+2*k]; xs[8*a+5+k]=x[6*a+2*k+1]; } } }
    const float* const ft=tab+TCQ_FT;
    // slot of the next coefficient from the sum of two level words (each byte: sum of two magnitudes clamped to 16),
    // as shuffle index of the rows: 4 * (NNB-1-bucket) + (0,1,2,3); sums of 16 and more give slot 0 (the last bucket)
    alignas(16) static constexpr uint8_t LUTB[16]={20,16,12,12,8,8,8,8,4,4,4,4,4,4,4,4};
    const I LUT=b_lut16(LUTB), OFS=i_set1(0x03020100);
    constexpr float INF=std::numeric_limits<float>::infinity();
    alignas(16) float c0[8]={0.f,INF,INF,INF,INF,INF,INF,INF};
    F cX=f_load(c0), cY=f_load(c0+4);
    I aX=i_zero(), aY=i_zero();
    alignas(16) int32_t t[8];
    for(int l=0;l<8;++l) t[l]=tcq_slot(0);
    const int r=start>0?(std::min(start,w.filled)&~7):0;
    if(r>0){
        cX=f_load(w.cost[r>>3]); cY=f_load(w.cost[r>>3]+4); aX=i_load(w.a1[r]); aY=i_load(w.a1[r]+4);
        if(r<n) for(int l=0;l<8;++l){ const int p=((w.wb[r-1]>>l)&1)?Q4_PO[l]:Q4_PE[l];
            t[l]=tcq_slot(nb_bucket((pos[r]>0)*(w.a1[r][l]&255)+(pos[r]>1)*(w.a1[r-1][p]&255))); }
    }
    I sX=i_add(b_rep(i_sll(i_load(t),2)),OFS), sY=i_add(b_rep(i_sll(i_load(t+4),2)),OFS);
    for(int b=r;b<n && b<r+8;b+=4) tcq_stage1(w,in,xs,b);
    constexpr uint8_t SL[8]={0,1,4,5,2,3,6,7};   // lane of state s (and state of lane s)
    const uint64_t* PW=tcq_parents().t;
    const auto back=[&](int m,unsigned ln){   // levels of [0, m) on the path that ends in lane ln before coefficient m
        uint64_t s8=uint64_t(ln)*8u;
        for(int i=m-1;i>=0;--i){
            const unsigned l=unsigned(s8>>3), odd=(unsigned(w.wb[i])>>l)&1u; const uint32_t word=uint32_t(w.a1[i+1][l]);
            const uint64_t p8=(PW[w.wb[i]]>>s8)&0x38u;                 // parent lane; lanes 4..7 use A1
            out[i]=w.sV[((p8>>5)&1u)*2+odd][i]&-int32_t(word!=0u); s8=p8;
        }
    };
    const int stop=in.eta?n:tcq_tail_from(y,n,r);
    const I sPure=i_add(b_rep(i_sll(i_set1(tcq_slot(0)),2)),OFS);
    for(int part=0;part<2;++part){
    if(part){   // the recursion stands before coefficient `stop`: try to cut the zero tail
        i_store(w.a1[stop],aX); i_store(w.a1[stop]+4,aY); f_store(w.cost[stop>>3],cX); f_store(w.cost[stop>>3]+4,cY);
        TcqTail& tl=w.tail; tcq_tail_pre(y,stop,n,tab,grp,tmp,lam,price,tl);
        const I pX=i_eq(sX,sPure), pY=i_eq(sY,sPure); const F inf=f_set1(INF);
        F tX=f_sel(pX,cX,inf), tY=f_sel(pY,cY,inf);
        const int L=n-stop;
        for(int t=0;t<L;++t){ const F AX=f_add(tX,f_dup(tl.z0+t)), AY=f_add(tY,f_dup(tl.z1+t)); tX=f_zip_lo(AX,AY); tY=f_swap(f_zip_hi(AX,AY)); }
        alignas(16) float lf[8], l0[8], cf[8], c0[8]; f_store(lf,tX); f_store(lf+4,tY); f_store(l0,cX); f_store(l0+4,cY);
        const unsigned pl=unsigned(i_mask8(pX,pY)); unsigned pure=0;
        for(int s=0;s<8;++s){ cf[s]=lf[SL[s]]; c0[s]=l0[SL[s]]; pure|=((pl>>SL[s])&1u)<<s; }
        int st;
#if defined(LXVOXEL_TCQ_TAILCHECK)
        ++tcq_tail_stat().tried;
#endif
        if(tcq_tail_wins(cf,c0,pure,tl,L,st)){
            for(int t=L%7;t>0;--t) st=TCQ_EVEN_PARENT[st];   // the state the chain started in
            for(int i=stop;i<n;++i) out[i]=0;
            back(stop,unsigned(SL[st])); w.filled=stop;
#if defined(LXVOXEL_TCQ_TAILCHECK)
            { std::unique_ptr<TcqTrace> chkp(new TcqTrace); TcqTrace& chk=*chkp; int32_t ref[TCQ_MAXN]; g_tcq_notail=true; tcq_quantize(y,n,ref,tab,grp,tmp,pos,lam,chk,0,price); g_tcq_notail=false;
              ++tcq_tail_stat().cut; tcq_tail_stat().coef+=uint64_t(L); if(std::memcmp(ref,out,sizeof(int32_t)*size_t(n))!=0){ ++tcq_tail_stat().bad; std::memcpy(out,ref,sizeof(int32_t)*size_t(n)); } }
#endif
            return;
        }
    }
    const int i1=part?n:stop;
    for(int i=part?stop:r;i<i1;++i){
        if((i&3)==0){
            if(i+8<n) tcq_stage1(w,in,xs,i+8);
            if((i&7)==0){ f_store(w.cost[i>>3],cX); f_store(w.cost[i>>3]+4,cY); }
        }
        i_store(w.a1[i],aX); i_store(w.a1[i]+4,aY);
        const int g=i&(TcqTrace::R-1);
        const uint32_t pk=uint32_t(w.sPk[g]);
        const float* const z0=ft+size_t(pk&511u)*8; const float* const z1=z0+TCQ_W*8;
        const F lp=f_dup(w.sLp+g), dz=f_dup(w.sDz+g);
        const Ctl kX=b_ctl(sX), kY=b_ctl(sY);
        const F jzX=f_madd(lp,i_bits(b_tbl32(z0,kX)),dz), jzY=f_madd(lp,i_bits(b_tbl32(z1,kY)),dz);
        const F jeX=f_madd(lp,i_bits(b_tbl32(z0+((pk>>9)&7u)*8,kX)),f_dup(w.sD[0]+g));
        const F joX=f_madd(lp,i_bits(b_tbl32(z0+((pk>>12)&7u)*8,kX)),f_dup(w.sD[1]+g));
        const F jeY=f_madd(lp,i_bits(b_tbl32(z1+((pk>>15)&7u)*8,kY)),f_dup(w.sD[2]+g));
        const F joY=f_madd(lp,i_bits(b_tbl32(z1+((pk>>18)&7u)*8,kY)),f_dup(w.sD[3]+g));
        // even branch: zero or the even candidate; word of the level that won
        const I wEX=i_andnot(f_lt(jzX,jeX),i_dup(w.sA[0]+g)), wEY=i_andnot(f_lt(jzY,jeY),i_dup(w.sA[2]+g));
        const F AX=f_add(cX,f_min(jzX,jeX)), AY=f_add(cY,f_min(jzY,jeY)), BX=f_add(cX,joX), BY=f_add(cY,joY);
        // butterfly
        const F EX=f_zip_lo(AX,AY), OX=f_swap(f_zip_lo(BX,BY)), EY=f_swap(f_zip_hi(AX,AY)), OY=f_zip_hi(BX,BY);
        const I dX=f_lt(OX,EX), dY=f_lt(OY,EY);
        cX=f_min(OX,EX); cY=f_min(OY,EY);
        const I wpX=i_zip_lo(wEX,wEY), wpY=i_swap(i_zip_hi(wEX,wEY));
        const I wO=i_dup2(w.sAo2[g]), wOm=i_dup2(w.sAom2[g]);   // the set of the odd parent is (0,1,0,1) in X' and in Y'
        const I m1=i_dup(w.sM1+g), m2=i_dup(w.sM2+g);
        const I amX=i_and(aX,m2), amY=i_and(aY,m2), amL=i_zip_lo(amX,amY), amH=i_zip_hi(amX,amY);
        const I sumX=i_sel(dX,i_add(wOm,i_swap(amL)),i_add(i_and(wpX,m1),amL));
        const I sumY=i_sel(dY,i_add(wOm,amH),i_add(i_and(wpY,m1),i_swap(amH)));
        sX=b_add(b_tbl16(LUT,sumX),OFS); sY=b_add(b_tbl16(LUT,sumY),OFS);
        aX=i_sel(dX,wO,wpX); aY=i_sel(dY,wO,wpY);
        w.wb[i]=uint8_t(i_mask8(dX,dY));
    }
    if(stop==n) break;
    }
    i_store(w.a1[n],aX); i_store(w.a1[n]+4,aY); if((n&7)==0){ f_store(w.cost[n>>3],cX); f_store(w.cost[n>>3]+4,cY); }
    alignas(16) float cf[8]; f_store(cf,cX); f_store(cf+4,cY);
    unsigned ln=0; for(int s=1;s<8;++s) ln=cf[SL[s]]<cf[ln]?SL[s]:ln;   // ties go to the lowest state as in the scalar search
    back(n,ln); w.filled=n;
}
#else
struct TcqTrace : TcqTraceScalar {};
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0,const float* price=nullptr){
    (void)start; tcq_quantize_scalar(y,n,out,tab,grp,tmp,pos,lam,tr,price);
}
#endif
#if !defined(__AVX2__) || defined(LXVOXEL_TCQ_SCALAR)
// Builds without the AVX2 search: the runs one after the other.
struct TcqJob { const float* y; int n; int32_t* out; const uint8_t* grp; const uint8_t* tmp; const uint8_t* pos; float lam; TcqTrace* w; int start; const float* price; const float* eta; };
inline void tcq_quantize_jobs(const float* tab,const TcqJob* jobs,int nj){
    for(int k=0;k<nj;++k){ const TcqJob& j=jobs[k]; const float* const keep=g_tcq_eta; g_tcq_eta=j.eta;
        tcq_quantize(j.y,j.n,j.out,tab,j.grp,j.tmp,j.pos,j.lam,*j.w,j.start,j.price); g_tcq_eta=keep; }
}
#endif

// ---------------------------------------------------------------- coefficient coding (TCQ indices)
// Per tile one zero flag; inside a non-zero tile each coordinate codes the union index after the A1 negation of
// Table D.3: |q| unary with contexted bins (union quantiser A0|A1, neighbourhood, temporal, group) and an
// Exp-Golomb-0 tail, then the sign with an adaptive bit per (union quantiser, min(|q|,3)): the two signs of an index
// are not equally likely, because the levels of A0 and A1 are not symmetric around zero.
inline bool encode_tcq(Encoder& e,Model& md,int m,const int32_t* q,const uint8_t* grp,const uint8_t* tmp,int ch,int& st){
    const int N=1<<m; int any=0; for(int i=0;i<N;++i) any|=q[i];
    if(m>0){ Bit& zb=zero_ctx(md,m,tmp[0],grp[0],ch); const unsigned nz=any!=0; e.put(zb.p0(),nz); zb.update(nz);
        if(!nz){ for(int i=0;i<N;++i) st=J2K_NEXT[st][0]; return true; } }
    for(int i=0;i<N;++i){
        const int a=j2k_set(st); int32_t k;
        if(!j2k_index(q[i],a,k)) return false;
        k=j2k_neg(k,a);
        const int s=std::abs(i>0?q[i-1]:0)+std::abs(i>1?q[i-2]:0);
        const uint32_t mag=uint32_t(std::abs(k));
        put_unary(e,coord_ctx(md,a,s,tmp[i],grp[i]),mag);
        if(mag){ Bit& b=md.sgn[size_t(j2k_sctx(a,mag))]; const unsigned neg=unsigned(k<0); e.put(b.p0(),neg); b.update(neg); }
        st=J2K_NEXT[st][mag&1u];
    }
    return true;
}
// T.801 D.4.1, full dequantisation with r = 0: the level of the index in the union quantiser of the state.
// The coder state is copied into a local for the tile: the stores to q (int32_t) could alias the uint32_t states
// behind a reference, and the compiler would reload them after every coefficient.
inline void decode_tcq(Decoder::Local& dl,Model& md,int m,int32_t* q,const uint8_t* grp,const uint8_t* tmp,int ch,int& st){
    const int N=1<<m;
    struct Sync { Decoder::Local& o; Decoder::Local d; explicit Sync(Decoder::Local& r):o(r),d(r){} ~Sync(){ o=d; } } sync(dl);
    Decoder::Local& d=sync.d;
    if(m>0){ Bit& zb=zero_ctx(md,m,tmp[0],grp[0],ch); const unsigned nz=d.get(zb.p0()); zb.update(nz);
        if(!nz){ std::memset(q,0,sizeof(int32_t)*size_t(N)); for(int i=0;i<N;++i) st=J2K_NEXT[st][0]; return; } }
    for(int i=0;i<N;++i){
        const int a=j2k_set(st);
        const int s=std::abs(i>0?q[i-1]:0)+std::abs(i>1?q[i-2]:0);
        const uint32_t mag=get_unary(d,coord_ctx(md,a,s,tmp[i],grp[i]));
        int32_t k=int32_t(mag);
        if(mag){ Bit& b=md.sgn[size_t(j2k_sctx(a,mag))]; const unsigned neg=d.get(b.p0()); b.update(neg); if(neg) k=-k; }
        q[i]=j2k_level(j2k_neg(k,a),a); st=J2K_NEXT[st][mag&1u];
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
inline int next_m(int rem){ return rem>=64?6:(31-lx_clz32(unsigned(rem))); }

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
    lx_tcq::Decoder::Local dl=d.open();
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
                lx_tcq::decode_tcq(dl,md,m,v,grp+p,tmp+p,ch,tst);
                for(int t=0;t<N;++t) q[size_t(bins[p+t])]=v[t];
                p+=N;
            }
        }
    }
    d.close(dl);
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        for(int i=0;i<g.k;++i) h.q[size_t(ch)][size_t(i)]=q[size_t(i)];
        h.k[size_t(ch)]=g.k;
    }
}

} // namespace lx_tile
LX_ISA_END
