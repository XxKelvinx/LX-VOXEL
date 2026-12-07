// LX-VOXEL INF (Intelligent Noise Fill) and BEC (Band Energy Correction): decoder side, and the encoder's in-process
// analysis decode.
// Format and symbol syntax: src/ext/inf.hpp. Per frame, after dequantisation, before floor fill and TNS synthesis:
//   - the TNS side information of the frame (INF version 4), range coded ahead of the INF symbols;
//   - per channel (only L for a mono core) and per group of `bands` directly coded ERB bands one index; above
//     `fillmin` the missing energy goes into the holes (coefficients whose integer is zero) as pseudo-noise, shaped by
//     a temporal envelope of `tslots` slots when the stream has one (INF); otherwise the group is scaled (BEC).
// Holes come from the decoder's integer state (v0.56 `robust`), so every ISA path and the encoder agree.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <mutex>
#include <vector>
#if defined(__SSE2__)
#include <immintrin.h>
#endif
#include "ext/inf.hpp"
#include "ext/tns.hpp"

#include "dsp/compiler.hpp"
LX_ISA_BEGIN   // one copy per instruction set (dsp/compiler.hpp)
namespace lx_fill {
// DCT-IV over one group of coefficients: the time course of that frequency range inside the block (index = time).
inline const float* dct4_table(int W){
    // v0.55 speed: one table per width, built once per process (was a thread_local map lookup per call).
    // The tables are read-only after construction; the first use of a width is serialised.
    static std::array<std::atomic<const float*>,1025> tab{};
    if(W<=1024){ if(const float* t=tab[size_t(W)].load(std::memory_order_acquire)) return t; }
    static std::mutex mu; std::lock_guard<std::mutex> lk(mu);
    static std::map<int,std::vector<float>> big;   // owner of every table
    auto& t=big[W];
    if(t.empty()){ t.resize(2*size_t(W)*size_t(W)); const double sc=std::sqrt(2.0/W);
        for(int a=0;a<W;++a) for(int b=0;b<W;++b) t[size_t(a)*size_t(W)+size_t(b)]=float(sc*std::cos(3.14159265358979323846/W*(a+0.5)*(b+0.5)));
        float* tt=t.data()+size_t(W)*size_t(W);   // second half: the same table transposed (row a, column b at tt[b*W+a])
        for(int a=0;a<W;++a) for(int b=0;b<W;++b) tt[size_t(b)*size_t(W)+size_t(a)]=t[size_t(a)*size_t(W)+size_t(b)]; }
    if(W<=1024) tab[size_t(W)].store(t.data(),std::memory_order_release);
    return t.data();
}
static inline void dct4(const float* in,float* out,int W){   // static: each ISA object keeps its own copy (an inline function would be merged across the SSE4.1 and AVX2 objects by the linker)
    const float* t=dct4_table(W);
    int a=0;
#if defined(__AVX2__) && defined(__FMA__)
    // v0.55 speed: 16 (then 4) output rows at once. Lane j of an accumulator sums its own row in the same order
    // b = 0..W-1, one multiply and one add per term like the SSE4.1 build of the scalar loop (no fusing).
    const float* tt=t+size_t(W)*size_t(W);
    for(;a+16<=W;a+=16){
        __m256d s0=_mm256_setzero_pd(),s1=_mm256_setzero_pd(),s2=_mm256_setzero_pd(),s3=_mm256_setzero_pd();
        for(int b=0;b<W;++b){
            const float* c=tt+size_t(b)*size_t(W)+size_t(a); const __m256d x=_mm256_set1_pd(double(in[b]));
            s0=_mm256_add_pd(s0,_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(c)),x));
            s1=_mm256_add_pd(s1,_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(c+4)),x));
            s2=_mm256_add_pd(s2,_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(c+8)),x));
            s3=_mm256_add_pd(s3,_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(c+12)),x));
        }
        _mm_storeu_ps(out+a,_mm256_cvtpd_ps(s0)); _mm_storeu_ps(out+a+4,_mm256_cvtpd_ps(s1));
        _mm_storeu_ps(out+a+8,_mm256_cvtpd_ps(s2)); _mm_storeu_ps(out+a+12,_mm256_cvtpd_ps(s3));
    }
    for(;a+4<=W;a+=4){
        __m256d s0=_mm256_setzero_pd();
        for(int b=0;b<W;++b) s0=_mm256_add_pd(s0,_mm256_mul_pd(_mm256_cvtps_pd(_mm_loadu_ps(tt+size_t(b)*size_t(W)+size_t(a))),_mm256_set1_pd(double(in[b]))));
        _mm_storeu_ps(out+a,_mm256_cvtpd_ps(s0));
    }
#elif defined(__SSE2__)
    // v0.64.2 speed: the same for CPUs without AVX2, 16 (then 2) output rows at once in 128-bit vectors. Up to
    // v0.64.1 this build summed one row at a time, and the serial additions of a row set the pace. Each lane still
    // sums its own row in the order b = 0..W-1 with one multiply and one add per term: same bits as before.
    const float* tt=t+size_t(W)*size_t(W);
    const auto ld2=[](const float* p){ return _mm_cvtps_pd(_mm_castpd_ps(_mm_load_sd(reinterpret_cast<const double*>(p)))); };
    for(;a+16<=W;a+=16){
        __m128d s0=_mm_setzero_pd(),s1=s0,s2=s0,s3=s0,s4=s0,s5=s0,s6=s0,s7=s0;
        for(int b=0;b<W;++b){
            const float* c=tt+size_t(b)*size_t(W)+size_t(a); const __m128d x=_mm_set1_pd(double(in[b]));
            s0=_mm_add_pd(s0,_mm_mul_pd(ld2(c),x));    s1=_mm_add_pd(s1,_mm_mul_pd(ld2(c+2),x));
            s2=_mm_add_pd(s2,_mm_mul_pd(ld2(c+4),x));  s3=_mm_add_pd(s3,_mm_mul_pd(ld2(c+6),x));
            s4=_mm_add_pd(s4,_mm_mul_pd(ld2(c+8),x));  s5=_mm_add_pd(s5,_mm_mul_pd(ld2(c+10),x));
            s6=_mm_add_pd(s6,_mm_mul_pd(ld2(c+12),x)); s7=_mm_add_pd(s7,_mm_mul_pd(ld2(c+14),x));
        }
        _mm_storeu_ps(out+a,_mm_movelh_ps(_mm_cvtpd_ps(s0),_mm_cvtpd_ps(s1)));
        _mm_storeu_ps(out+a+4,_mm_movelh_ps(_mm_cvtpd_ps(s2),_mm_cvtpd_ps(s3)));
        _mm_storeu_ps(out+a+8,_mm_movelh_ps(_mm_cvtpd_ps(s4),_mm_cvtpd_ps(s5)));
        _mm_storeu_ps(out+a+12,_mm_movelh_ps(_mm_cvtpd_ps(s6),_mm_cvtpd_ps(s7)));
    }
    for(;a+2<=W;a+=2){
        __m128d s0=_mm_setzero_pd();
        for(int b=0;b<W;++b) s0=_mm_add_pd(s0,_mm_mul_pd(ld2(tt+size_t(b)*size_t(W)+size_t(a)),_mm_set1_pd(double(in[b]))));
        const __m128 r=_mm_cvtpd_ps(s0); out[a]=_mm_cvtss_f32(r); out[a+1]=_mm_cvtss_f32(_mm_shuffle_ps(r,r,1));
    }
#endif
    for(;a<W;++a){ double s=0; const float* r=&t[size_t(a)*size_t(W)]; for(int b=0;b<W;++b) s+=double(r[b])*in[b]; out[a]=float(s); }
}

// v0.64.2 speed: fast DCT-IV of a power-of-two size P (one complex FFT of P/2 points, O(P log P)) for the
// time-shaped fill noise. The matrix product above is O(W^2); with groups of 40 to 210 bins it took 40 % of the
// decoder at 32 kbit/s. Unnormalised: the caller scales the result to the energy it needs.
//   v[n] = (x[2n] + i x[P-1-2n]) e^(-i pi (4n+1)/(4P)),  V = FFT(v) . e^(-i pi k/P),  X[2k] = Re V[k],  X[P-1-2k] = -Im V[k]
namespace {
struct FastDct4 {
    int P=0,M=0; std::vector<float> pc,ps,qc,qs,wc,ws,pcr,psr,qcR,qsR; std::vector<uint16_t> rev;
    void init(int p){
        P=p; M=p/2; pc.resize(size_t(M)); ps.resize(size_t(M)); qc.resize(size_t(M)); qs.resize(size_t(M)); rev.resize(size_t(M));
        const double pi=3.14159265358979323846;
        for(int n=0;n<M;++n){ const double a=pi*double(4*n+1)/(4.0*P), b=pi*double(n)/double(P);
            pc[size_t(n)]=float(std::cos(a)); ps[size_t(n)]=float(-std::sin(a)); qc[size_t(n)]=float(std::cos(b)); qs[size_t(n)]=float(-std::sin(b)); }
        // FFT twiddles, contiguous per stage: the stage with half length h reads wc[h+j], ws[h+j], j < h
        wc.assign(size_t(M),0.f); ws.assign(size_t(M),0.f);
        for(int h=1;h<M;h<<=1) for(int j=0;j<h;++j){ const double a=pi*double(j)/double(h); wc[size_t(h+j)]=float(std::cos(a)); ws[size_t(h+j)]=float(-std::sin(a)); }
        int bits=0; while((1<<bits)<M) ++bits;
        for(int n=0;n<M;++n){ int r=0; for(int b=0;b<bits;++b) r|=((n>>b)&1)<<(bits-1-b); rev[size_t(n)]=uint16_t(r); }
        // the same twiddles in the orders the vector stages read them: bit-reversed (pre), back to front (post)
        pcr.resize(size_t(M)); psr.resize(size_t(M)); qcR.resize(size_t(M)); qsR.resize(size_t(M));
        for(int n=0;n<M;++n){ pcr[rev[size_t(n)]]=pc[size_t(n)]; psr[rev[size_t(n)]]=ps[size_t(n)]; qcR[size_t(n)]=qc[size_t(M-1-n)]; qsR[size_t(n)]=qs[size_t(M-1-n)]; }
    }
    void stages(float* __restrict re,float* __restrict im) const {
        // stages h = 1 and 2 in one pass: their twiddles are 1 and -i, no multiplications
        for(int i=0;i<M;i+=4){
            const float a0r=re[i]+re[i+1], a0i=im[i]+im[i+1], a1r=re[i]-re[i+1], a1i=im[i]-im[i+1];
            const float b0r=re[i+2]+re[i+3], b0i=im[i+2]+im[i+3], b1r=re[i+2]-re[i+3], b1i=im[i+2]-im[i+3];
            re[i]=a0r+b0r; im[i]=a0i+b0i; re[i+2]=a0r-b0r; im[i+2]=a0i-b0i;
            re[i+1]=a1r+b1i; im[i+1]=a1i-b1r; re[i+3]=a1r-b1i; im[i+3]=a1i+b1r;
        }
        for(int h=4;h<M;h<<=1){
            const float* __restrict c=wc.data()+h; const float* __restrict s=ws.data()+h;
            for(int i=0;i<M;i+=2*h){
                float* __restrict ar=re+i; float* __restrict ai=im+i; float* __restrict br=re+i+h; float* __restrict bi=im+i+h;
                int j=0;
#if defined(__AVX2__) && defined(__FMA__)
                for(;j+8<=h;j+=8){
                    const __m256 xr=_mm256_loadu_ps(br+j), xi=_mm256_loadu_ps(bi+j), cc=_mm256_loadu_ps(c+j), ss=_mm256_loadu_ps(s+j);
                    const __m256 tr=_mm256_fmsub_ps(xr,cc,_mm256_mul_ps(xi,ss)), ti=_mm256_fmadd_ps(xr,ss,_mm256_mul_ps(xi,cc));
                    const __m256 ur=_mm256_loadu_ps(ar+j), ui=_mm256_loadu_ps(ai+j);
                    _mm256_storeu_ps(br+j,_mm256_sub_ps(ur,tr)); _mm256_storeu_ps(bi+j,_mm256_sub_ps(ui,ti));
                    _mm256_storeu_ps(ar+j,_mm256_add_ps(ur,tr)); _mm256_storeu_ps(ai+j,_mm256_add_ps(ui,ti));
                }
#endif
#if defined(__SSE2__)
                for(;j+4<=h;j+=4){
                    const __m128 xr=_mm_loadu_ps(br+j), xi=_mm_loadu_ps(bi+j), cc=_mm_loadu_ps(c+j), ss=_mm_loadu_ps(s+j);
                    const __m128 tr=_mm_sub_ps(_mm_mul_ps(xr,cc),_mm_mul_ps(xi,ss)), ti=_mm_add_ps(_mm_mul_ps(xr,ss),_mm_mul_ps(xi,cc));
                    const __m128 ur=_mm_loadu_ps(ar+j), ui=_mm_loadu_ps(ai+j);
                    _mm_storeu_ps(br+j,_mm_sub_ps(ur,tr)); _mm_storeu_ps(bi+j,_mm_sub_ps(ui,ti));
                    _mm_storeu_ps(ar+j,_mm_add_ps(ur,tr)); _mm_storeu_ps(ai+j,_mm_add_ps(ui,ti));
                }
#endif
                for(;j<h;++j){ const float tr=br[j]*c[j]-bi[j]*s[j], ti=br[j]*s[j]+bi[j]*c[j];
                    br[j]=ar[j]-tr; bi[j]=ai[j]-ti; ar[j]+=tr; ai[j]+=ti; }
            }
        }
    }
    // The fill noise through the transform, pre and post stage four values at once. y: P white draws; g: the slot
    // gains (S of them, S = 1, 2 or 4 and S <= P/2); X: all P coefficients. The draws go straight to the bit-reversed
    // places of the FFT input (the first P/2 as real parts, the rest as imaginary parts): which draw lands on which
    // time point does not matter for white noise, only its slot gain does, and that is periodic in the reversed
    // index (the slot of a time point is the top bits of its index).
    void run_noise(const float* __restrict y,const double* g,int S,float* __restrict X,float* __restrict re,float* __restrict im) const {
        float ga[4],gb[4];
        for(int j=0;j<4;++j){ const int q=j&(S-1); const int sl= S==4? ((q&1)<<1)|(q>>1) : q; ga[j]=float(g[sl]); gb[j]=float(g[S-1-sl]); }
        const float* __restrict c=pcr.data(); const float* __restrict s=psr.data();
        int r=0;
#if defined(__SSE2__)
        for(const __m128 va=_mm_loadu_ps(ga), vb=_mm_loadu_ps(gb); r+4<=M; r+=4){
            const __m128 a=_mm_mul_ps(_mm_loadu_ps(y+r),va), b=_mm_mul_ps(_mm_loadu_ps(y+M+r),vb), cc=_mm_loadu_ps(c+r), ss=_mm_loadu_ps(s+r);
            _mm_storeu_ps(re+r,_mm_sub_ps(_mm_mul_ps(a,cc),_mm_mul_ps(b,ss))); _mm_storeu_ps(im+r,_mm_add_ps(_mm_mul_ps(a,ss),_mm_mul_ps(b,cc)));
        }
#endif
        for(;r<M;++r){ const float a=y[r]*ga[r&3], b=y[M+r]*gb[r&3]; re[r]=a*c[r]-b*s[r]; im[r]=a*s[r]+b*c[r]; }
        stages(re,im);
        const float* __restrict qa=qc.data(); const float* __restrict qb=qs.data(); const float* __restrict ra=qcR.data(); const float* __restrict rb=qsR.data();
        int j=0;   // X[2j] = Re(V[j] q[j]),  X[2j+1] = -Im(V[M-1-j] q[M-1-j])
#if defined(__SSE2__)
        for(;j+4<=M;j+=4){
            const __m128 a=_mm_sub_ps(_mm_mul_ps(_mm_loadu_ps(re+j),_mm_loadu_ps(qa+j)),_mm_mul_ps(_mm_loadu_ps(im+j),_mm_loadu_ps(qb+j)));
            __m128 xr=_mm_loadu_ps(re+M-4-j), xi=_mm_loadu_ps(im+M-4-j); xr=_mm_shuffle_ps(xr,xr,0x1B); xi=_mm_shuffle_ps(xi,xi,0x1B);
            const __m128 b=_mm_sub_ps(_mm_setzero_ps(),_mm_add_ps(_mm_mul_ps(xr,_mm_loadu_ps(rb+j)),_mm_mul_ps(xi,_mm_loadu_ps(ra+j))));
            _mm_storeu_ps(X+2*j,_mm_unpacklo_ps(a,b)); _mm_storeu_ps(X+2*j+4,_mm_unpackhi_ps(a,b));
        }
#endif
        for(;j<M;++j){ const int k=M-1-j; X[2*j]=re[j]*qa[j]-im[j]*qb[j]; X[2*j+1]=-(re[k]*qb[k]+im[k]*qa[k]); }
    }
    // X: the first W of the P coefficients. re, im: scratch of P/2 floats each. x in time order.
    void run(const float* x,float* X,int W,float* __restrict re,float* __restrict im) const {
        for(int n=0;n<M;++n){ const float a=x[2*n], b=x[P-1-2*n]; const int r=rev[size_t(n)];
            re[r]=a*pc[size_t(n)]-b*ps[size_t(n)]; im[r]=a*ps[size_t(n)]+b*pc[size_t(n)]; }
        stages(re,im);
        const float* __restrict c=qc.data(); const float* __restrict s=qs.data();
        const int ke=std::min(M,(W+1)/2);                  // even outputs 2k < W
        for(int k=0;k<ke;++k) X[2*k]=re[k]*c[k]-im[k]*s[k];
        for(int k=(P-W+1)/2;k<M;++k) X[P-1-2*k]=-(re[k]*s[k]+im[k]*c[k]);   // odd outputs P-1-2k < W
    }
};
// v0.64.2 speed: sum of squares in double with eight partial sums. One running sum waits for each addition (the
// loops over all bins of a frame took 7 % of the decoder); the result differs from it in the last bits only.
inline double sumsq8(const float* __restrict x,int n){
    double e[8]={0,0,0,0,0,0,0,0}; int i=0;
    for(;i+8<=n;i+=8) for(int j=0;j<8;++j) e[j]+=double(x[i+j])*double(x[i+j]);
    for(;i<n;++i) e[0]+=double(x[i])*double(x[i]);
    return ((e[0]+e[1])+(e[2]+e[3]))+((e[4]+e[5])+(e[6]+e[7]));
}
// v0.64.2 speed: energy of v in the holes (h != 0), and v * sc into the holes; four bins at once, no branch on the data
inline double hole_energy(const float* __restrict v,const uint8_t* __restrict h,int n){
    int i=0; double e=0.0;
#if defined(__SSE4_1__)
    __m128 e0=_mm_setzero_ps(), e1=_mm_setzero_ps(); const __m128i z=_mm_setzero_si128();
    for(;i+8<=n;i+=8){
        uint32_t w0,w1; std::memcpy(&w0,h+i,4); std::memcpy(&w1,h+i+4,4);
        const __m128 a=_mm_andnot_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(int(w0))),z)),_mm_loadu_ps(v+i));
        const __m128 b=_mm_andnot_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(int(w1))),z)),_mm_loadu_ps(v+i+4));
        e0=_mm_add_ps(e0,_mm_mul_ps(a,a)); e1=_mm_add_ps(e1,_mm_mul_ps(b,b));
    }
    alignas(16) float t[4]; _mm_store_ps(t,_mm_add_ps(e0,e1)); e=(double(t[0])+double(t[1]))+(double(t[2])+double(t[3]));
#endif
    for(;i<n;++i){ const float a=h[i]?v[i]:0.f; e+=double(a)*a; }
    return e;
}
inline void hole_store(float* __restrict x,const float* __restrict v,const uint8_t* __restrict h,int n,float sc){
    int i=0;
#if defined(__SSE4_1__)
    const __m128 s=_mm_set1_ps(sc); const __m128i z=_mm_setzero_si128();
    for(;i+4<=n;i+=4){ uint32_t w; std::memcpy(&w,h+i,4);
        const __m128 keep=_mm_castsi128_ps(_mm_cmpeq_epi32(_mm_cvtepu8_epi32(_mm_cvtsi32_si128(int(w))),z));
        _mm_storeu_ps(x+i,_mm_blendv_ps(_mm_mul_ps(_mm_loadu_ps(v+i),s),_mm_loadu_ps(x+i),keep)); }
#endif
    for(;i<n;++i) if(h[i]) x[i]=v[i]*sc;
}
inline const FastDct4& fast_dct4(int P){   // P = 8, 16, ..., 1024
    static const struct Bank { FastDct4 t[8]; Bank(){ for(int i=0;i<8;++i) t[i].init(8<<i); } } bank;
    int i=0; while(i<7 && (8<<i)<P) ++i; return bank.t[i];
}
} // namespace

struct State {
    int nch=2;   // v0.57: channels that INF analyses and codes (1 = mono core, header flag 0x0800)
    bool has_inf=false; uint32_t infGen=0;
    float efq=1.5f, efmax=6.f, effill=4000.f; int efgrp=2;
    std::array<int,128> efPrev{}; int tnsPrev[4]={0,0,0,0};
    std::vector<float> oL, oR;          // original spectra of the frame (ANALYSE), zeros when decoding
    std::vector<uint8_t> holeBuf[2];
    uint32_t rs=1u;
    // v0.63, INF (Intelligent Noise Fill), stereo part: the fill noise of the two channels is as correlated as the
    // decoded coefficients of the band (leaky sums over the bands, so that a band with nothing coded leans on the
    // ones below). Up to v0.62 the two channels used independent noise: the highs of a centred source came out wide
    // and the side 1..4 dB too loud. The stream rs is reseeded per frame and group identically for both channels;
    // the right channel mixes it with its own stream ro. No bits.
    uint32_t ro=0x1234567u; bool mix_own=false, neg=false; float rho_cur=0.f, rho_own=0.f; int rho_pos=0; std::vector<float> scrY,scrX,scrF; std::vector<double> lvl10,lvl20,slot10,pwBuf; std::vector<int> symBuf; struct Pend{int lo,hi;double need;}; std::vector<Pend> pendBuf; float lvlQ=-1.f; double slotTq=-1.0; std::vector<float> rho_band; std::vector<int> rho_edge;
    void rho_prepare(const float* xl,const float* xr,const int* edge,int nb,int coded){
        rho_band.assign(size_t(nb),0.f); rho_edge.assign(edge,edge+nb+1);
        double cx=0,el=0,er=0;
        for(int b=0;b<nb;++b){ const int lo=edge[b],hi=std::min(edge[b+1],coded);
            double sc=0,sl=0,sr=0; int i=lo;   // v0.64.2 speed: partial sums (float lanes; rho only steers the noise mix)
#if defined(__SSE2__)
            if(hi-lo>=8){
                __m128 c0=_mm_setzero_ps(),l0=c0,r0=c0,c1=c0,l1=c0,r1=c0;
                for(;i+8<=hi;i+=8){
                    const __m128 a=_mm_loadu_ps(xl+i), q=_mm_loadu_ps(xr+i), a2=_mm_loadu_ps(xl+i+4), q2=_mm_loadu_ps(xr+i+4);
                    c0=_mm_add_ps(c0,_mm_mul_ps(a,q)); l0=_mm_add_ps(l0,_mm_mul_ps(a,a)); r0=_mm_add_ps(r0,_mm_mul_ps(q,q));
                    c1=_mm_add_ps(c1,_mm_mul_ps(a2,q2)); l1=_mm_add_ps(l1,_mm_mul_ps(a2,a2)); r1=_mm_add_ps(r1,_mm_mul_ps(q2,q2));
                }
                alignas(16) float t[4];
                _mm_store_ps(t,_mm_add_ps(c0,c1)); sc=(double(t[0])+double(t[1]))+(double(t[2])+double(t[3]));
                _mm_store_ps(t,_mm_add_ps(l0,l1)); sl=(double(t[0])+double(t[1]))+(double(t[2])+double(t[3]));
                _mm_store_ps(t,_mm_add_ps(r0,r1)); sr=(double(t[0])+double(t[1]))+(double(t[2])+double(t[3]));
            }
#endif
            for(;i<hi;++i){ const double a=xl[i], q=xr[i]; sc+=a*q; sl+=a*a; sr+=q*q; }
            cx=cx*0.5+sc; el=el*0.5+sl; er=er*0.5+sr;
            rho_band[size_t(b)]= (el>1e-30 && er>1e-30)? float(cx/std::sqrt(el*er)) : (b?rho_band[size_t(b-1)]:0.f); }
    }
    void seed_group(size_t fi,int lo,int c){ rs=uint32_t(fi)*2654435761u ^ uint32_t(lo)*40503u ^ 0x9E3779B9u;
        int b= (rho_pos<int(rho_band.size()) && rho_edge[size_t(rho_pos)]<=lo)? rho_pos : 0;   // groups come in rising order
        while(b+1<int(rho_band.size()) && rho_edge[size_t(b+1)]<=lo) ++b;
        rho_pos=b;
        rho_cur=rho_band.empty()?0.f:std::fmin(1.f,std::fmax(-1.f,rho_band[size_t(b)]));
        mix_own=(c==1 && std::fabs(rho_cur)<1.f); neg=(c==1 && rho_cur<0.f && !mix_own); rho_own=std::sqrt(1.f-rho_cur*rho_cur); }
    // v0.64.2 speed: n draws of rnd() times g. The generator runs as four interleaved chains (x[n+4] = A4 x[n] + C4),
    // which gives the same numbers in the same order without waiting for the previous one.
    void draw(float* __restrict y,int n,float g){
        constexpr uint32_t A=1664525u, C=1013904223u, A2=A*A, C2=C*(A+1u), A4=A2*A2, C4=C2*(A2+1u), A8=A4*A4, C8=C4*(A4+1u);
        constexpr float K=1.0f/8388608.0f;
        int t=0;
#if defined(__AVX2__)
        if(n>=8){
            alignas(32) uint32_t st[8]; { uint32_t x=rs; for(int j=0;j<8;++j){ x=x*A+C; st[j]=x; } }
            __m256i S=_mm256_load_si256(reinterpret_cast<const __m256i*>(st)), L=S;
            const __m256i a8=_mm256_set1_epi32(int(A8)), c8=_mm256_set1_epi32(int(C8));
            const __m256 k=_mm256_set1_ps(K), one=_mm256_set1_ps(1.0f);
            if(!mix_own){
                const __m256 sg=_mm256_set1_ps(neg?-g:g);
                for(;t+8<=n;t+=8){
                    const __m256 a=_mm256_sub_ps(_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_srli_epi32(S,8)),k),one);
                    _mm256_storeu_ps(y+t,_mm256_mul_ps(a,sg)); L=S; S=_mm256_add_epi32(_mm256_mullo_epi32(S,a8),c8);
                }
            } else {
                { uint32_t x=ro; for(int j=0;j<8;++j){ x=x*A+C; st[j]=x; } }
                __m256i O=_mm256_load_si256(reinterpret_cast<const __m256i*>(st)), LO=O;
                const __m256 r=_mm256_set1_ps(rho_cur), w=_mm256_set1_ps(rho_own), gg=_mm256_set1_ps(g);
                for(;t+8<=n;t+=8){
                    const __m256 a=_mm256_sub_ps(_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_srli_epi32(S,8)),k),one);
                    const __m256 b=_mm256_sub_ps(_mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_srli_epi32(O,8)),k),one);
                    _mm256_storeu_ps(y+t,_mm256_mul_ps(_mm256_add_ps(_mm256_mul_ps(r,a),_mm256_mul_ps(w,b)),gg));
                    L=S; S=_mm256_add_epi32(_mm256_mullo_epi32(S,a8),c8); LO=O; O=_mm256_add_epi32(_mm256_mullo_epi32(O,a8),c8);
                }
                ro=uint32_t(_mm256_extract_epi32(LO,7));
            }
            rs=uint32_t(_mm256_extract_epi32(L,7));
        }
#elif defined(__SSE4_1__)
        if(n>=4){
            alignas(16) uint32_t st[4]; { uint32_t x=rs; for(int j=0;j<4;++j){ x=x*A+C; st[j]=x; } }
            __m128i S=_mm_load_si128(reinterpret_cast<const __m128i*>(st)), L=S;
            const __m128i a4=_mm_set1_epi32(int(A4)), c4=_mm_set1_epi32(int(C4));
            const __m128 k=_mm_set1_ps(K), one=_mm_set1_ps(1.0f);
            if(!mix_own){
                const __m128 sg=_mm_set1_ps(neg?-g:g);
                for(;t+4<=n;t+=4){
                    const __m128 a=_mm_sub_ps(_mm_mul_ps(_mm_cvtepi32_ps(_mm_srli_epi32(S,8)),k),one);
                    _mm_storeu_ps(y+t,_mm_mul_ps(a,sg)); L=S; S=_mm_add_epi32(_mm_mullo_epi32(S,a4),c4);
                }
            } else {
                { uint32_t x=ro; for(int j=0;j<4;++j){ x=x*A+C; st[j]=x; } }
                __m128i O=_mm_load_si128(reinterpret_cast<const __m128i*>(st)), LO=O;
                const __m128 r=_mm_set1_ps(rho_cur), w=_mm_set1_ps(rho_own), gg=_mm_set1_ps(g);
                for(;t+4<=n;t+=4){
                    const __m128 a=_mm_sub_ps(_mm_mul_ps(_mm_cvtepi32_ps(_mm_srli_epi32(S,8)),k),one);
                    const __m128 b=_mm_sub_ps(_mm_mul_ps(_mm_cvtepi32_ps(_mm_srli_epi32(O,8)),k),one);
                    _mm_storeu_ps(y+t,_mm_mul_ps(_mm_add_ps(_mm_mul_ps(r,a),_mm_mul_ps(w,b)),gg));
                    L=S; S=_mm_add_epi32(_mm_mullo_epi32(S,a4),c4); LO=O; O=_mm_add_epi32(_mm_mullo_epi32(O,a4),c4);
                }
                ro=uint32_t(_mm_extract_epi32(LO,3));
            }
            rs=uint32_t(_mm_extract_epi32(L,3));
        }
#else
        if(n>=4){
            uint32_t s0=rs*A+C, s1=s0*A+C, s2=s1*A+C, s3=s2*A+C;
            if(!mix_own){
                const float sg=neg?-g:g;
                for(;t+4<=n;t+=4){
                    y[t]=(float(s0>>8)*K-1.0f)*sg; y[t+1]=(float(s1>>8)*K-1.0f)*sg; y[t+2]=(float(s2>>8)*K-1.0f)*sg; y[t+3]=(float(s3>>8)*K-1.0f)*sg;
                    rs=s3; s0=s0*A4+C4; s1=s1*A4+C4; s2=s2*A4+C4; s3=s3*A4+C4;
                }
            } else {
                uint32_t o0=ro*A+C, o1=o0*A+C, o2=o1*A+C, o3=o2*A+C; const float r=rho_cur, w=rho_own;
                for(;t+4<=n;t+=4){
                    y[t]  =(r*(float(s0>>8)*K-1.0f)+w*(float(o0>>8)*K-1.0f))*g; y[t+1]=(r*(float(s1>>8)*K-1.0f)+w*(float(o1>>8)*K-1.0f))*g;
                    y[t+2]=(r*(float(s2>>8)*K-1.0f)+w*(float(o2>>8)*K-1.0f))*g; y[t+3]=(r*(float(s3>>8)*K-1.0f)+w*(float(o3>>8)*K-1.0f))*g;
                    rs=s3; s0=s0*A4+C4; s1=s1*A4+C4; s2=s2*A4+C4; s3=s3*A4+C4;
                    ro=o3; o0=o0*A4+C4; o1=o1*A4+C4; o2=o2*A4+C4; o3=o3*A4+C4;
                }
            }
        }
#endif
        for(;t<n;++t) y[t]=rnd()*g;
    }
    float rnd(){ rs=rs*1664525u+1013904223u; const float a=float(rs>>8)*(1.0f/8388608.0f)-1.0f;
        if(!mix_own) return neg?-a:a;
        ro=ro*1664525u+1013904223u; const float b=float(ro>>8)*(1.0f/8388608.0f)-1.0f; return rho_cur*a+rho_own*b; }
    // One frame. cL/cR: dequantised L/R spectra (modified in place); delta: step of each directly coded band (0 = not
    // coded directly); zhl/zhr: holes from the integer state (1 hole, 0 coefficient, 2 = not known there: X==0).
    void process(float* cL,float* cR,int k,int coded,const int* edge,int nb,const float* delta,size_t fi,
                 const uint8_t* zhl,const uint8_t* zhr){
        lx_tns::current()=lx_tns::P2{};
        lx_inf::Control& xc=lx_inf::control();
        if(xc.mode!=lx_inf::OFF && xc.gen!=infGen){   // new stream: configuration from its INF header
            infGen=xc.gen; has_inf=true;
            efq=xc.p.q; efmax=xc.p.max; effill=xc.p.fillmin; efgrp=xc.p.bands;
            efPrev.fill(0);
            for(int& v:tnsPrev) v=0;
            if(xc.p.tns_lo<nb){ auto& tc=lx_tns::config();
                // v0.55: written only when different; the encoder's analysis decode (second thread) finds the encoder's
                // own values here and must not write while the quant loop reads them.
                bool same=tc.lo==xc.p.tns_lo && tc.order==xc.p.tns_order && tc.res==xc.p.tns_res && tc.nsplit==xc.p.tns_nsplit;
                for(int i=0;i<3;++i) same=same && tc.split[i]==xc.p.tns_split[i];
                if(!same){ tc.lo=xc.p.tns_lo; tc.order=xc.p.tns_order; tc.res=xc.p.tns_res; tc.nsplit=xc.p.tns_nsplit; for(int i=0;i<3;++i) tc.split[i]=xc.p.tns_split[i]; } } }
        else if(xc.mode==lx_inf::OFF && has_inf) has_inf=false;
        if(!has_inf) return;   // stream without INF trailer: core only
        rs=0x9E3779B9u^uint32_t(fi*2654435761u);
        const int xmode=xc.mode;
        int ok=0;
        size_t inf_fp=0;
        if(xmode==lx_inf::ANALYSE){ const size_t fp=xc.pos++; inf_fp=fp; if(fp<xc.origL.size()&&int(xc.origL[fp].size())==k){ oL=xc.origL[fp]; oR=xc.origR[fp]; ok=1; } }
        else { ok=1; if(int(oL.size())!=k){ oL.assign(size_t(k),0.f); oR.assign(size_t(k),0.f); } }
        if(xc.p.tns_lo<nb){
            // v0.47 TNS side information of this frame, range coded ahead of the INF symbols: per region the mode
            // (0 off, 1 one filter for both channels, 2 one per channel), then the quantised reflection coefficients.
            lx_tns::P2& T=lx_tns::current();
            if(xmode==lx_inf::ANALYSE && inf_fp<lx_tns::captured().size()) T=lx_tns::captured()[inf_fp];
            const int nreg=xc.p.tns_nsplit+1, p=xc.p.tns_order, lim=1<<(xc.p.tns_res-1);
            for(int g=0;g<nreg;++g){
                int m=int(T.mode[g]&15u); if(m>2) m=0;
                lx_inf::Model& mm=xc.tnsMode[g][tnsPrev[g]];
                if(xmode==lx_inf::APPLY) m=xc.get_sym(mm); else xc.put_sym(mm,m);
                tnsPrev[g]=m;
                for(int c=0;c<m;++c) for(int j=0;j<p;++j){
                    int v=std::max(0,std::min(2*lim-1,int(T.idx[g][c][j])+lim));
                    if(xmode==lx_inf::APPLY) v=xc.get_sym(xc.tnsIdx[j]); else xc.put_sym(xc.tnsIdx[j],v);
                    T.idx[g][c][j]=int8_t(v-lim);
                }
                T.mode[g]=uint8_t(m|(p<<4));
            }
            for(int g=nreg;g<4;++g) T.mode[g]=0;
        }
        float* X[2]={cL,cR}; const float* O[2]={oL.data(),oR.data()};
        // holes from the integer quantiser output; the float residues an FMA leaves there are cleared
        std::vector<uint8_t> (&hole)[2]=holeBuf;
        for(int c=0;c<2;++c){ hole[c].assign(size_t(k),0);
            // v0.64.2 speed: no branch on the data (the old loop took 5 to 9 % of the decoder), four bins at once
            const uint8_t* __restrict z=c?zhr:zhl; uint8_t* __restrict hc=hole[c].data(); float* __restrict xc=X[c];
            int i=0;
#if defined(__SSE4_1__)
            for(const __m128i two=_mm_set1_epi32(2), one=_mm_set1_epi32(1); i+4<=coded; i+=4){
                uint32_t zw; std::memcpy(&zw,z+i,4);
                const __m128i zi=_mm_cvtepu8_epi32(_mm_cvtsi32_si128(int(zw)));
                const __m128 xv=_mm_loadu_ps(xc+i);
                const __m128i x0=_mm_and_si128(_mm_castps_si128(_mm_cmpeq_ps(xv,_mm_setzero_ps())),one);
                const __m128i h=_mm_blendv_epi8(zi,x0,_mm_cmpeq_epi32(zi,two));
                const __m128i hb=_mm_packus_epi16(_mm_packus_epi32(h,h),h);
                const uint32_t hw=uint32_t(_mm_cvtsi128_si32(hb)); std::memcpy(hc+i,&hw,4);
                _mm_storeu_ps(xc+i,_mm_and_ps(xv,_mm_castsi128_ps(_mm_cmpeq_epi32(h,_mm_setzero_si128()))));
            }
#endif
            for(;i<coded;++i){ const uint8_t zi=z[i]; const float xv=xc[i]; const uint8_t h=zi==2? uint8_t(xv==0.f) : zi; hc[i]=h; xc[i]=h?0.f:xv; } }
        if(!ok) return;   // ANALYSE without the original of this frame: no symbols
        // fill range: band centre >= fillmin, in integers (0.5*(lo+hi)*24000/k >= fillmin)
        const int64_t fill_lim=int64_t(std::lround(double(effill)))*int64_t(k);
        static const double eoff=std::pow(10.0,double(-10.f)/10.0);   // level of an all-zero group: 10 dB below its quantisation noise
        if(nch>1) rho_prepare(X[0],X[1],edge,nb,coded);
        // v0.64.2 speed: the level steps as tables (same expressions as before, one std::pow per step instead of per group)
        if(lvlQ!=efq || int(lvl10.size())!=2*lx_inf::control().K+1){ const int K=lx_inf::control().K; lvlQ=efq; lvl10.resize(size_t(2*K+1)); lvl20.resize(size_t(2*K+1));
            for(int v=-K;v<=K;++v){ lvl10[size_t(v+K)]=std::pow(10.0,v*efq/10.0); lvl20[size_t(v+K)]=std::pow(10.0,v*efq/20.0); } }
        for(int c=0;c<nch;++c){   // v0.57 mono core (nch 1): only L is analysed / coded, the decoder copies it to R
            int efBelow=0;   // index of the last coded group below, same frame and channel
            auto& pend=pendBuf; pend.clear();   // fills that wait for the temporal envelope
            // group of efgrp ERB bands; one transmitted gain index per group/frame/channel
            for(int b0e=0;b0e<nb;b0e+=efgrp){
                const int b1e=std::min(nb,b0e+efgrp);
                const int lo=edge[b0e],hi=std::min(edge[b1e],coded); if(lo>=hi) continue;
                bool direct=true; for(int b=b0e;b<b1e;++b) if(delta[b]<=0.f) direct=false; if(!direct) continue;
                const double Ed=sumsq8(X[c]+lo,hi-lo); double Eo=0; int nh=0;
                { const uint8_t* __restrict hh=hole[c].data(); for(int i=lo;i<hi;++i) nh+=hh[i]; }
                // decoder: original energy unknown, only the index is used
                if(xmode!=lx_inf::APPLY){ Eo=sumsq8(O[c]+lo,hi-lo);   // encoder-side target from the MDCT+MDST pseudo-spectrum
                    double Po=0,Pd=0; for(int i=lo;i<hi;++i){ const int a=std::max(0,i-1),b2=std::min(k-1,i+1);
                        const double so=0.5*(double(O[c][b2])-O[c][a]), sd=0.5*(double(X[c][b2])-X[c][a]);
                        Po+=double(O[c][i])*O[c][i]+so*so; Pd+=double(X[c][i])*X[c][i]+sd*sd; }
                    if(Pd>1e-20){ Eo=Ed*Po/Pd; } }
                int idx=0;
                const int gidx=(c*64+b0e)&127; const int ctx=lx_inf::context(efPrev[gidx],efBelow,nh,hi-lo);
                // all-zero group: reference level = uniform quantisation noise of the band steps (delta^2/12 per bin)
                const bool empty=(nh==hi-lo); double Eref=Ed;
                if(empty){ Eref=0; for(int b=b0e;b<b1e;++b){ const int l2=edge[b],h2=std::min(edge[b+1],coded); if(h2>l2) Eref+=double(h2-l2)*double(delta[b])*delta[b]/12.0; }
                    Eref*=eoff; }
                const bool in_fill=int64_t(lo+hi)*12000>=fill_lim;
                const bool can_empty=empty && Eref>1e-30 && in_fill;
                if(empty && !can_empty) continue;   // no symbol: nothing to scale and no fill allowed here
                if(xmode==lx_inf::APPLY) idx=xc.get(ctx);
                else { idx = Eo<1e-20? -xc.K : int(std::lround(std::max(-double(efmax),std::min(double(efmax),10.0*std::log10(Eo/Eref)))/efq));
                       if(empty && idx<=-xc.K) idx=-xc.K;
                       idx=std::max(-xc.K,std::min(xc.K,idx)); xc.put(ctx,idx); }
                efPrev[gidx]=idx; efBelow=idx;
                if(empty){ if(idx<=-xc.K) continue; }   // -K on an empty group = stay silent
                else if(idx==0) continue;
                const double target=Eref*lvl10[size_t(idx+xc.K)];
                if((empty || idx>0) && in_fill && nh>0){
                    const double need=target-(empty?0.0:Ed);
                    if(xc.p.tslots>0){ pend.push_back({lo,hi,need}); continue; }
                    // one draw per bin, hole or not, keeps the two channels in step (the same numbers as up to v0.64.1)
                    const int W=hi-lo; scrY.resize(size_t(W)); seed_group(fi,lo,c); draw(scrY.data(),W,1.0f);
                    const uint8_t* hh=hole[c].data()+lo; const double es=hole_energy(scrY.data(),hh,W);
                    if(es>1e-30) hole_store(X[c]+lo,scrY.data(),hh,W,float(std::sqrt(need/es)));
                } else { const float sc=float(lvl20[size_t(idx+xc.K)]); float* __restrict xs=X[c]; for(int i=lo;i<hi;++i) xs[i]*=sc; }
            }
            if(!pend.empty()){
                // Temporal envelope of the fill: measured on the original over all groups that are filled (encoder),
                // sent as tslots symbols, applied to the noise before it goes into the holes.
                const int S=xc.p.tslots; const double tq=double(xc.p.tq); auto& sym=symBuf; sym.assign(size_t(S),0); std::vector<float> y,xf;
                if(xmode==lx_inf::ANALYSE){
                    std::vector<double> tot(size_t(S),0.0); double sum=0;
                    for(const auto& g:pend){ const int W=g.hi-g.lo; y.resize(size_t(W)); dct4(O[c]+g.lo,y.data(),W);
                        for(int t=0;t<W;++t){ const double e=double(y[size_t(t)])*y[size_t(t)]; tot[size_t((t*S)/W)]+=e; sum+=e; } }
                    for(int s=0;s<S;++s){ const double d=10.0*std::log10((tot[size_t(s)]*S+1e-30)/(sum+1e-30)); sym[size_t(s)]=std::max(-xc.KE,std::min(xc.KE,int(std::lround(d/tq)))); }
                }
                int prev=0;
                for(int s=0;s<S;++s){ const int ctx= s==0? 9 : prev+xc.KE; if(xmode==lx_inf::APPLY) sym[size_t(s)]=xc.get_env(ctx); else xc.put_env(ctx,sym[size_t(s)]); prev=sym[size_t(s)]; }
                auto& pw=pwBuf; pw.assign(size_t(S),1.0); double mean=0;
                if(slotTq!=tq || int(slot10.size())!=2*xc.KE+1){ slotTq=tq; slot10.resize(size_t(2*xc.KE+1));
                    for(int v=-xc.KE;v<=xc.KE;++v) slot10[size_t(v+xc.KE)]=std::pow(10.0,v*tq/10.0); }
                for(int s=0;s<S;++s){ pw[size_t(s)]=slot10[size_t(sym[size_t(s)]+xc.KE)]; mean+=pw[size_t(s)]; }
                mean/=S; for(auto& v:pw) v=std::sqrt(v/mean);
                // v0.64.2 speed: the noise is drawn on P >= W time points (P the next power of two, at least 8), shaped
                // by the slots and transformed with the fast DCT-IV; the group takes the first W coefficients. That is
                // the same noise process (white inside the band, the slot envelope over the block) on a finer time
                // grid; up to v0.64.1 it was W points and a W x W matrix. The draw differs, the statistics do not.
                for(const auto& g:pend){ const int W=g.hi-g.lo; int P=8; while(P<W) P<<=1;
                    scrY.resize(size_t(P)); scrX.resize(size_t(P)); scrF.resize(size_t(P)); seed_group(fi,g.lo,c);
                    float* const yy=scrY.data(); const float* const xf=scrX.data();
                    if((S==1 || S==2 || S==4) && 2*S<=P){ draw(yy,P,1.0f); fast_dct4(P).run_noise(yy,pw.data(),S,scrX.data(),scrF.data(),scrF.data()+P/2); }
                    else {
                        for(int s=0;s<S;++s){ const int t0=(s*P+S-1)/S, t1=((s+1)*P+S-1)/S; draw(yy+t0,t1-t0,float(pw[size_t(s)])); }   // slot of t = floor(t*S/P)
                        fast_dct4(P).run(yy,scrX.data(),W,scrF.data(),scrF.data()+P/2);
                    }
                    const uint8_t* hh=hole[c].data()+g.lo; const double es=hole_energy(xf,hh,W);
                    if(es>1e-30) hole_store(X[c]+g.lo,xf,hh,W,float(std::sqrt(g.need/es))); }
            }
        }
    }
};
inline State& state(){ static State s; return s; }
}
LX_ISA_END
