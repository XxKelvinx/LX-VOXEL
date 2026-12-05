// Portable BW64 = RM(1,6) + 2 RM(3,6) + 4 D64 nearest-point search.
// Same multistage list algorithm as the AVX2 kernel (mode 3): rank the 128
// RM(1,6) cosets by the FWHT of the level-1 reliabilities, decode RM(3,6) on
// the level-2 log-likelihoods with the recursive Plotkin min-sum decoder under
// the kernel's automorphism permutations, repair D64 parity at the cheapest
// coordinate.  Encoder-only: results need not be bit-identical to AVX2.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include "quant/bw64_perm_table.hpp"

namespace {
void fwht64(float* w){ for(int k=1;k<64;k<<=1) for(int i=0;i<64;i+=2*k) for(int j=0;j<k;++j){ const float u=w[i+j],v=w[i+j+k]; w[i+j]=u+v; w[i+j+k]=u-v; } }
uint64_t rm1(int a){ uint64_t c=0; for(int i=0;i<64;++i){ int b=a&1; for(int k=0;k<6;++k) b^=((a>>(k+1))&(i>>k)&1); c|=uint64_t(b)<<i; } return c; }
const std::array<uint64_t,128>& rmtab(){ static const std::array<uint64_t,128> t=[](){std::array<uint64_t,128> r{};for(int i=0;i<128;++i)r[size_t(i)]=rm1(i);return r;}(); return t; }

// Soft min-sum Plotkin decoder for RM(R,M); in[] are LLRs (positive favours 0).
template<int M,int R> void rmdec(const float* in,uint8_t* out){
    constexpr int N=1<<M;
    if constexpr(R==0){ float s=0.f; for(int i=0;i<N;++i) s+=in[i]; const uint8_t b=s<0.f; for(int i=0;i<N;++i) out[i]=b; }
    else if constexpr(R>=M){ for(int i=0;i<N;++i) out[i]=in[i]<0.f; }
    else {
        constexpr int H=N/2; float lv[H],lu[H]; uint8_t v[H],u[H];
        for(int i=0;i<H;++i){ const float a=in[i],b=in[i+H]; lv[i]=std::copysign(std::min(std::fabs(a),std::fabs(b)),a*b); }
        rmdec<M-1,R-1>(lv,v);
        for(int i=0;i<H;++i) lu[i]=in[i]+(v[i]?-in[i+H]:in[i+H]);
        rmdec<M-1,R>(lu,u);
        for(int i=0;i<H;++i){ out[i]=u[i]; out[i+H]=uint8_t(u[i]^v[i]); }
    }
}
} // namespace

static float bw64_search(const float* y,const float* weight,float* out,bool c1_zero);
extern "C" float lx_bw64_r6_quant_scalar(const float* y,const float* weight,float* out){ return bw64_search(y,weight,out,false); }
// Nearest point of the sublattice 2 RM(3,6) + 4 D64 (level-1 coset fixed to 0).
extern "C" float lx_bw64_sub2_quant(const float* y,float* out){ return bw64_search(y,nullptr,out,true); }
static float bw64_search(const float* y,const float* weight,float* out,bool c1_zero){
    auto W=[&](int i){ return weight?weight[i]:1.f; };
    float score[64];
    for(int i=0;i<64;++i){ const float r=y[i]-2.f*std::nearbyint(y[i]*.5f); score[i]=(1.f-2.f*std::fabs(r))*W(i); }
    fwht64(score);
    struct Cand{ float val; uint8_t id; } cs[64];
    for(int i=0;i<64;++i){ const float v=score[i]; cs[i]={-std::fabs(v),uint8_t(2*i+(v<0.f))}; }
    constexpr int OC=16;
    std::nth_element(cs,cs+OC,cs+64,[](Cand a,Cand b){return a.val<b.val;});
    std::sort(cs,cs+OC,[](Cand a,Cand b){return a.val<b.val;});
    static constexpr int first[4]={48,55,51,30}, rest[2]={46,17};   // kernel mode 3
    static constexpr int first_w[4]={0,1,2,3}, rest_w[2]={0,1};       // kernel mode 0 (weighted)
    const float early=23.6f;
    float best=1e30f; uint64_t bc1=0,bc3=0;
    float e0[64],e1[64],p0[64],p1[64],llr[64],in[64]; uint8_t par0[64],par1[64],bits[64],got[64];
    const int oc_used=c1_zero?1:OC;
    for(int o=0;o<oc_used;++o){
        if(o==8 && !weight && best<early) break;                      // same early exit as the kernel's second batch
        const uint64_t c1=c1_zero?0ull:rmtab()[cs[o].id];
        for(int i=0;i<64;++i){
            const float c=float((c1>>i)&1u), wi=W(i);
            const float z0=(y[i]-c)*.25f, z1=(y[i]-c-2.f)*.25f;
            const float n0=std::nearbyint(z0), n1=std::nearbyint(z1);
            par0[i]=uint8_t(int32_t(n0)&1); par1[i]=uint8_t(int32_t(n1)&1);
            const float r0=(z0-n0)*4.f, r1=(z1-n1)*4.f;
            e0[i]=r0*r0*wi; e1[i]=r1*r1*wi;
            p0[i]=(1.f-2.f*std::fabs(z0-n0))*16.f*wi; p1[i]=(1.f-2.f*std::fabs(z1-n1))*16.f*wi;
            llr[i]=e1[i]-e0[i];
        }
        const int* picks=(o<8)?(weight?first_w:first):(weight?rest_w:rest);
        const int np=(o<8)?4:2;
        for(int s=0;s<np;++s){
            const auto& P=lx_bw64_perm[size_t(picks[s])];
            for(int i=0;i<64;++i) in[i]=llr[P[size_t(i)]];
            rmdec<6,3>(in,bits);
            for(int i=0;i<64;++i) got[P[size_t(i)]]=bits[i];
            float sum=0.f,pen=1e30f; unsigned par=0;
            for(int i=0;i<64;++i){ sum+=got[i]?e1[i]:e0[i]; pen=std::min(pen,got[i]?p1[i]:p0[i]); par^=got[i]?par1[i]:par0[i]; }
            const float d=sum+(par?pen:0.f);
            if(d<best){ best=d; bc1=c1; bc3=0; for(int i=0;i<64;++i) bc3|=uint64_t(got[i])<<i; }
        }
    }
    int parity=0,imin=0; float bp=1e30f;
    for(int i=0;i<64;++i){
        const float base=float((bc1>>i)&1u)+2.f*float((bc3>>i)&1u);
        const float z=(y[i]-base)*.25f, n=std::nearbyint(z);
        parity^=int(n)&1;
        const float pen=(16.f-32.f*std::fabs(z-n))*W(i);
        if(pen<bp){ bp=pen; imin=i; }
        out[i]=base+4.f*n;
    }
    if(parity) out[imin]+=(y[imin]>=out[imin])?4.f:-4.f;
    return best;
}
