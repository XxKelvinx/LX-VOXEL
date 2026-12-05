#pragma once
// Nearest-point search for the Construction-D family L_m (see bw_coset_coder.hpp)
// used to tile an arbitrary direct-coded coordinate count n:
//   n = 64*a + sum_m b_m 2^m  (binary decomposition of n mod 64).
// All searches minimise the diagonal-weighted distance sum_i w_i (y_i-q_i)^2
// (w == nullptr: uniform).  m=6 uses the AVX2 BW64 kernel; m<=5 are exact or
// near-ML multistage decoders.
#include <cstdint>
#include <cmath>
#include <cstring>
#include <array>
#include <limits>
#include <algorithm>
#include <vector>
#include "quant/bw64_r6_api.hpp"
#include "quant/lattice_cfg.hpp"

namespace lx_bwq {

static inline float W(const float* w,int i){ return w?w[i]:1.f; }

// nearest point of c + 2Z (one coordinate), returns squared error
static inline float near_coset2(float y,int c,int32_t& q){
    const float t=std::nearbyint((y-float(c))*0.5f); q=int32_t(c)+2*int32_t(t); const float e=y-float(q); return e*e;
}

// D_N: round, then repair odd parity at the cheapest coordinate (Conway-Sloane).
static inline float dn_nearest(const float* y,int n,int32_t* q,const float* w=nullptr){
    float err=0.f,best=std::numeric_limits<float>::infinity(); int wi=0; int par=0;
    for(int i=0;i<n;++i){
        q[i]=int32_t(std::nearbyint(y[i])); const float e=y[i]-float(q[i]); err+=W(w,i)*e*e; par^=q[i]&1;
        const float inc=W(w,i)*(1.f-2.f*std::fabs(e));      // cost of rounding the other way
        if(inc<best){best=inc;wi=i;}
    }
    if(par){ const float e=y[wi]-float(q[wi]); q[wi]+=(e>=0.f)?1:-1; err+=best; }
    return err;
}

// RM(1,m) codeword a (m+1 bits): bit_i = a0 ^ <a_hi, i>
static inline uint64_t rm1_word(unsigned a,int m){
    uint64_t c=0; const int N=1<<m;
    for(int i=0;i<N;++i){ unsigned b=a&1u; for(int k=0;k<m;++k) b^=((a>>(k+1))&(unsigned(i)>>k)&1u); c|=uint64_t(b)<<i; }
    return c;
}
struct Rm1Tab { std::array<std::array<uint64_t,128>,7> t{}; Rm1Tab(){ for(int m=0;m<=6;++m) for(unsigned a=0;a<(2u<<m) && a<128u;++a) t[size_t(m)][a]=rm1_word(a,m);} };
static inline const Rm1Tab& rm1tab(){ static const Rm1Tab t; return t; }

// m=2 (D4) and m=3 (E8): RM(1,m) + 2Z^N, exhaustive over 2^(m+1) cosets. Exact.
static inline void quant_rm1_plus_2z(const float* y,int m,int32_t* q,const float* w){
    const int N=1<<m; float best=std::numeric_limits<float>::infinity(); int32_t t[8];
    for(unsigned a=0;a<(2u<<m);++a){
        const uint64_t c=rm1tab().t[size_t(m)][a]; float e=0.f;
        for(int i=0;i<N;++i) e+=W(w,i)*near_coset2(y[i],int((c>>i)&1u),t[i]);
        if(e<best){best=e;std::memcpy(q,t,sizeof(int32_t)*size_t(N));}
    }
}

// m=4 (BW16): RM(1,4) + 2 D16, exhaustive over 32 cosets, exact D16 step.
static inline void quant_bw16(const float* y,int32_t* q,const float* w){
    float best=std::numeric_limits<float>::infinity(); float u[16]; int32_t t[16];
    for(unsigned a=0;a<32u;++a){
        const uint64_t c=rm1tab().t[4][a];
        for(int i=0;i<16;++i) u[i]=(y[i]-float((c>>i)&1u))*0.5f;
        const float e=4.f*dn_nearest(u,16,t,w);
        if(e<best){best=e;for(int i=0;i<16;++i)q[i]=int32_t((c>>i)&1u)+2*t[i];}
    }
}

// m=5: RM(1,5) + 2[RM(3,5) + 2Z^32].  Level 2 is Construction A over the
// extended Hamming code RM(3,5) (checks: all-ones and the 5 coordinate
// functions, i.e. syndrome = XOR of positions, parity = weight).  Near-ML soft
// correction: weight-1 (odd parity) or the 16 exact weight-2 pairs (even).
static inline void quant_l5(const float* y,int32_t* q,const float* w){
    float best=std::numeric_limits<float>::infinity();
    float d0[32],d1[32]; int32_t e0[32],e1[32]; uint8_t hb[32];
    for(unsigned a=0;a<64u;++a){
        const uint64_t c=rm1tab().t[5][a];
        float base=0.f; unsigned S=0,P=0;
        for(int i=0;i<32;++i){
            const float u=(y[i]-float((c>>i)&1u))*0.5f;
            d0[i]=4.f*W(w,i)*near_coset2(u,0,e0[i]); d1[i]=4.f*W(w,i)*near_coset2(u,1,e1[i]);
            hb[i]=uint8_t(d1[i]<d0[i]); base+=hb[i]?d1[i]:d0[i];
            if(hb[i]){S^=unsigned(i);P^=1u;}
        }
        float corr=0.f; int f0=-1,f1=-1;
        if(P){ f0=int(S); corr=std::fabs(d1[f0]-d0[f0]); }
        else if(S){ corr=std::numeric_limits<float>::infinity();
            for(int i=0;i<32;++i){ const int j=i^int(S); if(j<i) continue; const float cc=std::fabs(d1[i]-d0[i])+std::fabs(d1[j]-d0[j]); if(cc<corr){corr=cc;f0=i;f1=j;} } }
        const float tot=base+corr;
        if(tot<best){
            best=tot;
            for(int i=0;i<32;++i){ const unsigned bit=hb[i]^unsigned(i==f0||i==f1); q[i]=int32_t((c>>i)&1u)+2*(bit?e1[i]:e0[i]); }
        }
    }
}

// Dependent quantisation: Viterbi over the 4-state trellis for a whole segment.
// Per state the two nearest reconstruction values of its quantiser are tried
// (plus 0); cost = squared error (the rate term is left to the global step).
static inline void tcq_viterbi(const float* y,int n,int32_t* out){
    constexpr uint8_t NX[4][2]={{0,2},{2,0},{1,3},{3,1}};
    constexpr float INF=std::numeric_limits<float>::infinity();
    std::vector<float> cost(4,INF),nc(4); cost[0]=0.f;
    std::vector<int32_t> val(size_t(n)*4); std::vector<uint8_t> from(size_t(n)*4);
    for(int i=0;i<n;++i){
        std::fill(nc.begin(),nc.end(),INF);
        for(int st=0;st<4;++st){
            if(!(cost[size_t(st)]<INF)) continue;
            int32_t ks[3]; int nk=0;
            if(st<2){ const float kf=std::floor(y[i]*0.5f); ks[nk++]=int32_t(kf); ks[nk++]=int32_t(kf)+1; }
            else { const float u=y[i]; const float kf=std::floor((u+(u>0.f?1.f:-1.f))*0.5f); ks[nk++]=int32_t(kf); ks[nk++]=int32_t(kf)+1; }
            ks[nk++]=0;
            for(int c=0;c<nk;++c){
                const int32_t k=ks[c]; const int32_t v=st<2?2*k:2*k-(k>0)+(k<0);
                const float e=y[i]-float(v); const float j=cost[size_t(st)]+e*e;
                const int ns=NX[st][k&1];
                if(j<nc[size_t(ns)]){ nc[size_t(ns)]=j; val[size_t(i)*4+size_t(ns)]=v; from[size_t(i)*4+size_t(ns)]=uint8_t(st); }
            }
        }
        cost.swap(nc);
    }
    int st=0; for(int s=1;s<4;++s) if(cost[size_t(s)]<cost[size_t(st)]) st=s;
    for(int i=n-1;i>=0;--i){ out[i]=val[size_t(i)*4+size_t(st)]; st=from[size_t(i)*4+size_t(st)]; }
}

// Packing radius^2 of L_m (min norm / 4): 32/4 for BW64 down to 1/4 for Z.
static inline float zero_radius2(int m){ static constexpr float r2[7]={0.25f,0.25f,0.5f,1.f,2.f,4.f,8.f}; return r2[m]; }

// Generic: quantize y (dimension 2^m) to L_m under weights w (may be null).
// Exact zero shortcut: |y|_w^2 < w_min * rho^2 places y strictly inside the
// Voronoi cell of 0 for the weighted metric.
static inline bool quant_family(const float* y,int m,int fam,int32_t* q,const float* w=nullptr){
    const int N=1<<m;
    if(m==0 || fam==lx_lattice::Z){ for(int i=0;i<N;++i) q[i]=int32_t(std::nearbyint(y[i])); return true; }
    if(fam==lx_lattice::D){ dn_nearest(y,N,q,w); return true; }
    float e=0.f,wmin=std::numeric_limits<float>::infinity();
    for(int i=0;i<N;++i){ e+=W(w,i)*y[i]*y[i]; wmin=std::min(wmin,W(w,i)); }
    if(e<wmin*zero_radius2(m)){ std::memset(q,0,sizeof(int32_t)*size_t(N)); return true; }
    switch(m){
        case 6: return lx_bw64_r6::quantize(y,w,q,nullptr);
        case 5: quant_l5(y,q,w); return true;
        case 4: quant_bw16(y,q,w); return true;
        case 3: case 2: quant_rm1_plus_2z(y,m,q,w); return true;
        default: for(int i=0;i<N;++i) q[i]=int32_t(std::nearbyint(y[i])); return true;
    }
}

} // namespace lx_bwq
