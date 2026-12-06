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
    const uint32_t v=t-uint32_t(Model::NBIN)+1u; const unsigned k=31u-unsigned(__builtin_clz(v));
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
constexpr int TCQ_ROWS=2*Model::NNB*Model::NT*Model::NG, TCQ_W=Model::NBIN+1, TCQ_SGN=TCQ_ROWS*TCQ_W, TCQ_FT=TCQ_SGN+16,
              TCQ_TAB=TCQ_FT+Model::NT*Model::NG*2*TCQ_W*8;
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
}
static inline const float* tcq_ft(const float* tab,int rb,int set,int j){ return tab+TCQ_FT+(((rb*2+set)*TCQ_W)+j)*8; }

// Optional per-coefficient term eta_i: J = (u-v)^2 + lambda*price*R - eta_i*v^2 (nullptr = none). The encoder sets
// it only for bands that must decode to zero (v0.48 fix, eta = -1e9: every non-zero candidate is prohibitive).
inline thread_local const float* g_tcq_eta=nullptr;

// Candidate arithmetic, written out operation by operation (explicit fused multiply-add) so that the scalar search
// and the vector search give the same bits whatever the compiler's contraction policy is.
static inline float tcq_fmadd(float a,float b,float c){   // a*b + c
#if defined(__FMA__)
    return std::fma(a,b,c);
#else
    return a*b+c;
#endif
}
static inline float tcq_fnmadd(float a,float b,float c){   // c - a*b
#if defined(__FMA__)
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

// Entropy-constrained TCQ: Viterbi over the eight states minimising  e^2 + lambda * R,  R = exact code length of
// the index under the current adaptive model (survivor-path neighbourhood, sign included). T.801 leaves the
// encoder's search open (D.3 is informative); the decoder only follows the state machine.
// pos[i] = index of coordinate i inside its coding tile (neighbourhood resets).
#if !defined(__AVX2__)
// Scalar search (also the reference of the vector search: same bits). No resume, `start` is ignored.
struct TcqTrace { int32_t val[TCQ_MAXN][8]; uint8_t from[TCQ_MAXN][8]; };
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& tr,int start=0,const float* price=nullptr){
    (void)start;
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
#else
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
static inline __attribute__((always_inline)) void tcq_stage1(TcqTrace& w,const TcqIn& in,int b,int part){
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
static __attribute__((noinline)) void tcq_stage1_all(TcqTrace& w,const TcqIn& in,int b){ tcq_stage1(w,in,b,-1); }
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
inline void tcq_quantize(const float* y,int n,int32_t* out,const float* tab,const uint8_t* grp,const uint8_t* tmp,const uint8_t* pos,float lam,TcqTrace& w,int start=0,const float* price=nullptr){
    static_assert(Model::NNB==6 && Model::NT*Model::NG*2*TCQ_W<512,"slot table, packed rows");
    TcqIn in{y,price,g_tcq_eta,grp,tmp,pos,lam,n,{}};
    { const float* x=tab+TCQ_SGN;   // sign costs by 2*min(|index|,3) + negative; |index| = 0 costs nothing
      for(int a=0;a<2;++a) in.xz[a]=_mm256_setr_ps(0.f,0.f,x[6*a],x[6*a+1],x[6*a+2],x[6*a+3],x[6*a+4],x[6*a+5]); }
    const float* const ft=tab+TCQ_FT;
    const __m256i PE=_mm256_setr_epi32(0,2,5,7,1,3,4,6), PO=_mm256_setr_epi32(1,3,4,6,0,2,5,7);
    const __m256i LUT=_mm256_broadcastsi128_si256(_mm_setr_epi8(5,4,3,3,2,2,2,2,1,1,1,1,1,1,1,1)), C=_mm256_set1_epi32(int(0x80808070u));
    __m256 cost=_mm256_blend_ps(_mm256_set1_ps(std::numeric_limits<float>::infinity()),_mm256_setzero_ps(),1);
    __m256i a1=_mm256_setzero_si256();
    alignas(32) int32_t t[8];
    for(int l=0;l<8;++l) t[l]=tcq_slot(0);
    const int r=start>0?(start&~7):0;
    if(r>0){
        cost=_mm256_load_ps(w.cost[r>>3]); a1=_mm256_load_si256((const __m256i*)w.a1[r]);
        if(r<n) for(int l=0;l<8;++l){ const int p=((w.wb[r-1]>>l)&1)?J2K_PO[l]:J2K_PE[l];
            t[l]=tcq_slot(nb_bucket((pos[r]>0)*(w.a1[r][l]&255)+(pos[r]>1)*(w.a1[r-1][p]&255))); }
    }
    __m256i idx=_mm256_load_si256((const __m256i*)t);
    for(int b=r;b<n && b<r+16;b+=8) tcq_stage1_all(w,in,b);
    for(int i=r;i<n;++i){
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
    }
    _mm256_store_si256((__m256i*)w.a1[n],a1); if((n&7)==0) _mm256_store_ps(w.cost[n>>3],cost);
    alignas(32) float cf[8]; _mm256_store_ps(cf,cost);
    unsigned st=0; for(unsigned s=1;s<8;++s) st=cf[s]<cf[st]?s:st;
    const uint64_t* PW=tcq_parents().t; uint64_t s8=uint64_t(st)*8u;
    for(int i=n-1;i>=0;--i){
        const uint32_t word=uint32_t(w.a1[i+1][s8>>3]); const uint64_t p8=(PW[w.wb[i]]>>s8)&0x38u;
        out[i]=w.sV[((p8>>4)&1u)*2+(word>>8)][i]&-int32_t((word&255u)!=0u); s8=p8;
    }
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
inline void decode_tcq(Decoder& d,Model& md,int m,int32_t* q,const uint8_t* grp,const uint8_t* tmp,int ch,int& st){
    const int N=1<<m;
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
