// LX-VOXEL energy fill / band gain correction "EFX" (decoder side, and the encoder's in-process analysis decode).
// Format and symbol syntax: src/ext/efx.hpp. Per frame, after dequantisation, before floor fill and TNS synthesis:
//   - the TNS side information of the frame (EFX version 4), range coded ahead of the EFX symbols;
//   - per channel (only L for a mono core) and per group of `bands` directly coded ERB bands one index; above
//     `fillmin` the missing energy goes into the holes (coefficients whose integer is zero) as pseudo-noise, shaped by
//     a temporal envelope of `tslots` slots when the stream has one; otherwise the group is scaled.
// Holes come from the decoder's integer state (v0.56 `robust`), so every ISA path and the encoder agree.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <map>
#include <mutex>
#include <vector>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif
#include "ext/efx.hpp"
#include "ext/tns.hpp"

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
#endif
    for(;a<W;++a){ double s=0; const float* r=&t[size_t(a)*size_t(W)]; for(int b=0;b<W;++b) s+=double(r[b])*in[b]; out[a]=float(s); }
}

struct State {
    int nch=2;   // v0.57: channels that EFX analyses and codes (1 = mono core, header flag 0x0800)
    bool efx=false; uint32_t efxGen=0;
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
    uint32_t ro=0x1234567u; bool mix_own=false, neg=false; float rho_cur=0.f; std::vector<float> rho_band; std::vector<int> rho_edge;
    void rho_prepare(const float* xl,const float* xr,const int* edge,int nb,int coded){
        rho_band.assign(size_t(nb),0.f); rho_edge.assign(edge,edge+nb+1);
        double cx=0,el=0,er=0;
        for(int b=0;b<nb;++b){ const int lo=edge[b],hi=std::min(edge[b+1],coded); cx*=0.5; el*=0.5; er*=0.5;
            for(int i=lo;i<hi;++i){ cx+=double(xl[i])*xr[i]; el+=double(xl[i])*xl[i]; er+=double(xr[i])*xr[i]; }
            rho_band[size_t(b)]= (el>1e-30 && er>1e-30)? float(cx/std::sqrt(el*er)) : (b?rho_band[size_t(b-1)]:0.f); }
    }
    void seed_group(size_t fi,int lo,int c){ rs=uint32_t(fi)*2654435761u ^ uint32_t(lo)*40503u ^ 0x9E3779B9u;
        int b=0; while(b+1<int(rho_band.size()) && rho_edge[size_t(b+1)]<=lo) ++b;
        rho_cur=rho_band.empty()?0.f:std::fmin(1.f,std::fmax(-1.f,rho_band[size_t(b)]));
        mix_own=(c==1 && std::fabs(rho_cur)<1.f); neg=(c==1 && rho_cur<0.f && !mix_own); }
    float rnd(){ rs=rs*1664525u+1013904223u; const float a=float(rs>>8)*(1.0f/8388608.0f)-1.0f;
        if(!mix_own) return neg?-a:a;
        ro=ro*1664525u+1013904223u; const float b=float(ro>>8)*(1.0f/8388608.0f)-1.0f; const float r=rho_cur; return r*a+std::sqrt(1.f-r*r)*b; }
    // One frame. cL/cR: dequantised L/R spectra (modified in place); delta: step of each directly coded band (0 = not
    // coded directly); zhl/zhr: holes from the integer state (1 hole, 0 coefficient, 2 = not known there: X==0).
    void process(float* cL,float* cR,int k,int coded,const int* edge,int nb,const float* delta,size_t fi,
                 const uint8_t* zhl,const uint8_t* zhr){
        lx_tns::current()=lx_tns::P2{};
        lx_efx::Control& xc=lx_efx::control();
        if(xc.mode!=lx_efx::OFF && xc.gen!=efxGen){   // new stream: configuration from its EFX header
            efxGen=xc.gen; efx=true;
            efq=xc.p.q; efmax=xc.p.max; effill=xc.p.fillmin; efgrp=xc.p.bands;
            efPrev.fill(0);
            for(int& v:tnsPrev) v=0;
            if(xc.p.tns_lo<nb){ auto& tc=lx_tns::config();
                // v0.55: written only when different; the encoder's analysis decode (second thread) finds the encoder's
                // own values here and must not write while the quant loop reads them.
                bool same=tc.lo==xc.p.tns_lo && tc.order==xc.p.tns_order && tc.res==xc.p.tns_res && tc.nsplit==xc.p.tns_nsplit;
                for(int i=0;i<3;++i) same=same && tc.split[i]==xc.p.tns_split[i];
                if(!same){ tc.lo=xc.p.tns_lo; tc.order=xc.p.tns_order; tc.res=xc.p.tns_res; tc.nsplit=xc.p.tns_nsplit; for(int i=0;i<3;++i) tc.split[i]=xc.p.tns_split[i]; } } }
        else if(xc.mode==lx_efx::OFF && efx) efx=false;
        if(!efx) return;   // stream without EFX trailer: core only
        rs=0x9E3779B9u^uint32_t(fi*2654435761u);
        const int xmode=xc.mode;
        int ok=0;
        size_t efx_fp=0;
        if(xmode==lx_efx::ANALYSE){ const size_t fp=xc.pos++; efx_fp=fp; if(fp<xc.origL.size()&&int(xc.origL[fp].size())==k){ oL=xc.origL[fp]; oR=xc.origR[fp]; ok=1; } }
        else { ok=1; if(int(oL.size())!=k){ oL.assign(size_t(k),0.f); oR.assign(size_t(k),0.f); } }
        if(xc.p.tns_lo<nb){
            // v0.47 TNS side information of this frame, range coded ahead of the EFX symbols: per region the mode
            // (0 off, 1 one filter for both channels, 2 one per channel), then the quantised reflection coefficients.
            lx_tns::P2& T=lx_tns::current();
            if(xmode==lx_efx::ANALYSE && efx_fp<lx_tns::captured().size()) T=lx_tns::captured()[efx_fp];
            const int nreg=xc.p.tns_nsplit+1, p=xc.p.tns_order, lim=1<<(xc.p.tns_res-1);
            for(int g=0;g<nreg;++g){
                int m=int(T.mode[g]&15u); if(m>2) m=0;
                lx_efx::Model& mm=xc.tnsMode[g][tnsPrev[g]];
                if(xmode==lx_efx::APPLY) m=xc.get_sym(mm); else xc.put_sym(mm,m);
                tnsPrev[g]=m;
                for(int c=0;c<m;++c) for(int j=0;j<p;++j){
                    int v=std::max(0,std::min(2*lim-1,int(T.idx[g][c][j])+lim));
                    if(xmode==lx_efx::APPLY) v=xc.get_sym(xc.tnsIdx[j]); else xc.put_sym(xc.tnsIdx[j],v);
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
            const uint8_t* z=c?zhr:zhl; for(int i=0;i<coded;++i){ const uint8_t h=z[i]==2? uint8_t(X[c][i]==0.f) : z[i]; hole[c][size_t(i)]=h; if(h) X[c][i]=0.f; } }
        if(!ok) return;   // ANALYSE without the original of this frame: no symbols
        // fill range: band centre >= fillmin, in integers (0.5*(lo+hi)*24000/k >= fillmin)
        const int64_t fill_lim=int64_t(std::lround(double(effill)))*int64_t(k);
        static const double eoff=std::pow(10.0,double(-10.f)/10.0);   // level of an all-zero group: 10 dB below its quantisation noise
        if(nch>1) rho_prepare(X[0],X[1],edge,nb,coded);
        for(int c=0;c<nch;++c){   // v0.57 mono core (nch 1): only L is analysed / coded, the decoder copies it to R
            int efBelow=0;   // index of the last coded group below, same frame and channel
            struct Pend{int lo,hi;double need;}; std::vector<Pend> pend;   // fills that wait for the temporal envelope
            // group of efgrp ERB bands; one transmitted gain index per group/frame/channel
            for(int b0e=0;b0e<nb;b0e+=efgrp){
                const int b1e=std::min(nb,b0e+efgrp);
                const int lo=edge[b0e],hi=std::min(edge[b1e],coded); if(lo>=hi) continue;
                bool direct=true; for(int b=b0e;b<b1e;++b) if(delta[b]<=0.f) direct=false; if(!direct) continue;
                double Eo=0,Ed=0; int nh=0; for(int i=lo;i<hi;++i){ Eo+=double(O[c][i])*O[c][i]; Ed+=double(X[c][i])*X[c][i]; nh+=hole[c][size_t(i)]; }
                if(xmode==lx_efx::APPLY) Eo=0;   // decoder: original energy unknown, only the index is used
                else { // encoder-side target from the MDCT+MDST pseudo-spectrum
                    double Po=0,Pd=0; for(int i=lo;i<hi;++i){ const int a=std::max(0,i-1),b2=std::min(k-1,i+1);
                        const double so=0.5*(double(O[c][b2])-O[c][a]), sd=0.5*(double(X[c][b2])-X[c][a]);
                        Po+=double(O[c][i])*O[c][i]+so*so; Pd+=double(X[c][i])*X[c][i]+sd*sd; }
                    if(Pd>1e-20){ Eo=Ed*Po/Pd; } }
                int idx=0;
                const int gidx=(c*64+b0e)&127; const int ctx=lx_efx::context(efPrev[gidx],efBelow,nh,hi-lo);
                // all-zero group: reference level = uniform quantisation noise of the band steps (delta^2/12 per bin)
                const bool empty=(nh==hi-lo); double Eref=Ed;
                if(empty){ Eref=0; for(int b=b0e;b<b1e;++b){ const int l2=edge[b],h2=std::min(edge[b+1],coded); if(h2>l2) Eref+=double(h2-l2)*double(delta[b])*delta[b]/12.0; }
                    Eref*=eoff; }
                const bool in_fill=int64_t(lo+hi)*12000>=fill_lim;
                const bool can_empty=empty && Eref>1e-30 && in_fill;
                if(empty && !can_empty) continue;   // no symbol: nothing to scale and no fill allowed here
                if(xmode==lx_efx::APPLY) idx=xc.get(ctx);
                else { idx = Eo<1e-20? -xc.K : int(std::lround(std::max(-double(efmax),std::min(double(efmax),10.0*std::log10(Eo/Eref)))/efq));
                       if(empty && idx<=-xc.K) idx=-xc.K;
                       idx=std::max(-xc.K,std::min(xc.K,idx)); xc.put(ctx,idx); }
                efPrev[gidx]=idx; efBelow=idx;
                if(empty){ if(idx<=-xc.K) continue; }   // -K on an empty group = stay silent
                else if(idx==0) continue;
                const double target=Eref*std::pow(10.0,idx*efq/10.0);
                if((empty || idx>0) && in_fill && nh>0){
                    const double need=target-(empty?0.0:Ed);
                    if(xc.p.tslots>0){ pend.push_back({lo,hi,need}); continue; }
                    std::vector<float> sh(size_t(hi-lo),0.f); double es=0; seed_group(fi,lo,c);
                    // one draw per bin, hole or not, keeps the two channels in step
                    for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]){ (void)rnd(); continue; } const float v=rnd(); sh[size_t(i-lo)]=v; es+=double(v)*v; }
                    if(es>1e-30){ const float sc=float(std::sqrt(need/es)); for(int i=lo;i<hi;++i) if(hole[c][size_t(i)]) X[c][i]=sh[size_t(i-lo)]*sc; }
                } else { const float sc=float(std::pow(10.0,idx*efq/20.0)); for(int i=lo;i<hi;++i) X[c][i]*=sc; }
            }
            if(!pend.empty()){
                // Temporal envelope of the fill: measured on the original over all groups that are filled (encoder),
                // sent as tslots symbols, applied to the noise before it goes into the holes.
                const int S=xc.p.tslots; const double tq=double(xc.p.tq); std::vector<int> sym(size_t(S),0); std::vector<float> y,xf;
                if(xmode==lx_efx::ANALYSE){
                    std::vector<double> tot(size_t(S),0.0); double sum=0;
                    for(const auto& g:pend){ const int W=g.hi-g.lo; y.resize(size_t(W)); dct4(O[c]+g.lo,y.data(),W);
                        for(int t=0;t<W;++t){ const double e=double(y[size_t(t)])*y[size_t(t)]; tot[size_t((t*S)/W)]+=e; sum+=e; } }
                    for(int s=0;s<S;++s){ const double d=10.0*std::log10((tot[size_t(s)]*S+1e-30)/(sum+1e-30)); sym[size_t(s)]=std::max(-xc.KE,std::min(xc.KE,int(std::lround(d/tq)))); }
                }
                int prev=0;
                for(int s=0;s<S;++s){ const int ctx= s==0? 9 : prev+xc.KE; if(xmode==lx_efx::APPLY) sym[size_t(s)]=xc.get_env(ctx); else xc.put_env(ctx,sym[size_t(s)]); prev=sym[size_t(s)]; }
                std::vector<double> pw(size_t(S),1.0); double mean=0;
                for(int s=0;s<S;++s){ pw[size_t(s)]=std::pow(10.0,sym[size_t(s)]*tq/10.0); mean+=pw[size_t(s)]; }
                mean/=S; for(auto& v:pw) v=std::sqrt(v/mean);
                for(const auto& g:pend){ const int W=g.hi-g.lo; y.resize(size_t(W)); xf.resize(size_t(W)); seed_group(fi,g.lo,c);
                    for(int t=0;t<W;++t) y[size_t(t)]=rnd()*float(pw[size_t((t*S)/W)]);
                    dct4(y.data(),xf.data(),W);
                    double es=0; for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) es+=double(xf[size_t(i-g.lo)])*xf[size_t(i-g.lo)];
                    if(es>1e-30){ const float sc=float(std::sqrt(g.need/es)); for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) X[c][i]=xf[size_t(i-g.lo)]*sc; } }
            }
        }
    }
};
inline State& state(){ static State s; return s; }
}
