// Research-only spectral hole filling for LX-Voxel (decoder side).  Not part of any format.
// Fills coefficients that dequantised to exactly 0 (TCQ holes) in directly coded bands.
// All behaviour is driven by environment variables; with LX_FILL unset nothing changes.
//
//  LX_FILL=<mode>        single mode for every band (see enum), or
//  LX_FILL_SET=a,b,c     oracle selection per band group & frame & channel among these modes
//                        (needs LX_FILL_ORACLE=<dump from encoder LX_DUMP_ORIG>); mode 0 = keep the hole.
//                        The selection cost is accumulated with an adaptive model (context: previous
//                        choice of the same group/channel) and printed as "fill_side_bits <n>".
//  LX_FILL_RHO           level / gain of the predictor output (default 1)
//  LX_FILL_CLAMP         |fill| <= CLAMP*delta*gain (0 = no clamp, default 1)  (consistency with a zero decision)
//  LX_FILL_MU            NLMS step for the adaptive AR modes (default 0.1)
//  LX_FILL_GATE          0 all directly coded bands, 1 only bands with >=1 non-zero coefficient,
//                        2 decoder-side reliability gate (prediction gain on non-zero coeffs > LX_FILL_GTHR dB)
//  LX_FILL_GROUP         ERB bands per selection group (default 4)
//  LX_FILL_CRIT          oracle criterion 0 = MSE on hole coefficients, 1 = log-energy match + MSE guard
//  LX_FILL_BIAS          oracle: a fill must beat the hole by this relative margin (default 0)
//  LX_FILL_FMIN/FMAX     frequency window in Hz
#pragma once
#include <array>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <string>
#include <map>
#include <atomic>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif
#include <mutex>
#include "ext/efx.hpp"
#include "research/tns.hpp"

namespace lx_fill {
enum Mode : int { NONE=0, NOISE=1, NEG2=2, AR2LMS=3, MAGPREV=4, PVOC=5, FOLD=6, ENVNOISE=7, AR1LMS=8, AR3LMS=9, PREV1=10, AVG2=11, PVOC2=12, SIGNRES=13, SIGNALL=14, ENERGYFILL=15 };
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
inline double& fill_seconds(){ static double t=0.0; return t; }   // research timing
inline float envf(const char* n,float d){const char*p=std::getenv(n);return p?float(std::atof(p)):d;}
inline int envi(const char* n,int d){const char*p=std::getenv(n);return p?std::atoi(p):d;}

struct State {
    bool on=false, oracle=false;
    int single=0; std::vector<int> set; float efq=1.5f, efmax=6.f, effill=4000.f, efrel=1.f; int efshape=1, efgrp=2, efpseudo=0, efstride=1; std::vector<float> spreadLv; int spreadOracle=1; float spfmin=4000.f; int spPrev[2]={0,0}; std::array<uint64_t,8> spHist{}; int pfMode=0, pfOracle=1; float pfFmin=8000.f; int pfPrev[2]={0,0}; std::array<uint64_t,2> pfOn{}; float tau=0.5f, rho=1.f, clamp=1.f, mu=0.1f, gthr=3.f, bias=0.f, fmin=0.f, fmax=24000.f;
    int gate=0, group=4, crit=0;
    // history (long frames only)
    int hk=0; int nhist=0;
    int nch=2;   // v0.57: channels that EFX analyses and codes (1 = mono core, header flag 0x0800)
    std::vector<float> h1[2], h2[2], h3[2], w1[2], w2[2], w3[2], pe[2];
    std::array<float,64> relE[2]{}, relX[2]{};   // reliability per ERB band: prediction error / energy on non-zero coeffs
    // oracle
    FILE* orf=nullptr; std::vector<float> oL, oR;
    // selection cost model
    std::map<int, std::vector<double>> cnt; std::vector<int> prevChoice; double sidebits=0.0, sxo=0, sxx=0, soo=0; uint64_t nsel=0, nfill=0;
    uint32_t rs=1u;
    bool efx=false; uint32_t efxGen=0; std::array<int,128> efPrev{}; int tnsPrev[4]={0,0,0,0}; int nmPrev[2][16]{}; int nTypePrev=0;
    void init(){
        if(on||!(std::getenv("LX_FILL")||std::getenv("LX_FILL_SET"))) return;
        on=true; single=envi("LX_FILL",0);
        if(const char* s=std::getenv("LX_FILL_SET")){ std::string t(s); size_t p=0; while(p<t.size()){ size_t q=t.find(',',p); if(q==std::string::npos) q=t.size(); set.push_back(std::atoi(t.substr(p,q-p).c_str())); p=q+1; } oracle=true; }
        rho=envf("LX_FILL_RHO",1.f); clamp=envf("LX_FILL_CLAMP",1.f); mu=envf("LX_FILL_MU",0.1f); gthr=envf("LX_FILL_GTHR",3.f);
        gate=envi("LX_FILL_GATE",0); group=std::max(1,envi("LX_FILL_GROUP",4)); crit=envi("LX_FILL_CRIT",0); bias=envf("LX_FILL_BIAS",0.f);
        fmin=envf("LX_FILL_FMIN",0.f); fmax=envf("LX_FILL_FMAX",24000.f);
        tau=envf("LX_FILL_TAU",0.5f);
        if(single>=SIGNRES) oracle=true;
        efq=envf("LX_EF_Q",1.5f); efmax=envf("LX_EF_MAX",6.f); effill=envf("LX_EF_FILLMIN",4000.f); efshape=envi("LX_EF_SHAPE",1); efgrp=std::max(1,envi("LX_EF_BANDS",2)); efrel=envf("LX_EF_HOLEREL",1.f); efpseudo=envi("LX_EF_PSEUDO",0); efstride=std::max(1,envi("LX_EF_TSTRIDE",1));
        if(const char* sl=std::getenv("LX_SPREAD")){ std::string t(sl); size_t p=0; while(p<t.size()){ size_t q=t.find(',',p); if(q==std::string::npos) q=t.size(); spreadLv.push_back(float(std::atof(t.substr(p,q-p).c_str()))); p=q+1; } }
        spreadOracle=envi("LX_SPREAD_ORACLE",1); pfMode=envi("LX_PFILL",0); pfOracle=envi("LX_PFILL_ORACLE",1); pfFmin=envf("LX_PFILL_FMIN",8000.f); spfmin=envf("LX_SPREAD_FMIN",4000.f);
        if(oracle){ const char* p=std::getenv("LX_FILL_ORACLE"); orf=p?std::fopen(p,"rb"):nullptr; if(!orf){ std::fprintf(stderr,"fill: oracle file missing\n"); oracle=false; } }
    }
    ~State(){ if(adump) std::fclose(adump); if(repl){ std::fclose(repl); std::fprintf(stderr,"replace ok %llu bad %llu\n",(unsigned long long)repl_ok,(unsigned long long)repl_bad); } if(on&&!efx){ std::fprintf(stderr,"fill_side_bits %.1f selections %llu fills %llu oracle_corr %.4f spread_hist %llu/%llu/%llu/%llu pfill_on %llu/%llu\n",sidebits,(unsigned long long)nsel,(unsigned long long)nfill, sxo/std::sqrt(sxx*soo+1e-30),(unsigned long long)spHist[0],(unsigned long long)spHist[1],(unsigned long long)spHist[2],(unsigned long long)spHist[3],(unsigned long long)pfOn[1],(unsigned long long)(pfOn[0]+pfOn[1])); } if(orf) std::fclose(orf); }
    std::map<int,std::array<double,2>> bcnt;
    double bitcost(int ctx,int bit){ auto& c=bcnt[ctx]; if(c[0]==0&&c[1]==0){c[0]=0.5;c[1]=0.5;} const double p=c[size_t(bit)]/(c[0]+c[1]); c[size_t(bit)]+=1.0; return -std::log2(p); }
    float rnd(){ rs=rs*1664525u+1013904223u; return float(rs>>8)*(1.0f/8388608.0f)-1.0f; }
    void reset_hist(int k){ hk=k; nhist=0; for(int c=0;c<2;++c){ h1[c].assign(size_t(k),0.f); h2[c].assign(size_t(k),0.f); h3[c].assign(size_t(k),0.f);
        w1[c].assign(size_t(k),0.f); w2[c].assign(size_t(k),0.f); w3[c].assign(size_t(k),0.f); pe[c].assign(size_t(k),0.f); relE[c].fill(0.f); relX[c].fill(0.f);} }
    // prediction of coefficient i, channel c, for mode m (current frame spectrum x for intra modes)
    float predict(int m,int c,int i,int k,const float* x,float lvl){
        switch(m){
            case NOISE: return lvl*1.7320508f*rnd();
            case NEG2: return nhist>=2? -h2[c][size_t(i)] : 0.f;
            case PREV1: return nhist>=1? h1[c][size_t(i)] : 0.f;
            case AVG2: return nhist>=2? 0.5f*(h1[c][size_t(i)]-h2[c][size_t(i)]) : 0.f;
            case AR1LMS: return nhist>=1? w1[c][size_t(i)]*h1[c][size_t(i)] : 0.f;
            case AR2LMS: return nhist>=2? w1[c][size_t(i)]*h1[c][size_t(i)]+w2[c][size_t(i)]*h2[c][size_t(i)] : 0.f;
            case AR3LMS: return nhist>=3? w1[c][size_t(i)]*h1[c][size_t(i)]+w2[c][size_t(i)]*h2[c][size_t(i)]+w3[c][size_t(i)]*h3[c][size_t(i)] : 0.f;
            case MAGPREV: return nhist>=1? std::fabs(h1[c][size_t(i)])*(rnd()<0.f?-1.f:1.f) : 0.f;
            case ENVNOISE: { if(nhist<1) return 0.f; const float a=std::fabs(h1[c][size_t(std::max(0,i-1))]),b=std::fabs(h1[c][size_t(i)]),d=std::fabs(h1[c][size_t(std::min(k-1,i+1))]);
                             return (0.25f*a+0.5f*b+0.25f*d)*1.7320508f*rnd(); }
            case PVOC: case PVOC2: {
                if(nhist<1) return 0.f;
                // pseudo-complex value of the previous frame (MDCT + MDST estimate from neighbours), phase advance pi*(i+0.5) per hop
                const float re=h1[c][size_t(i)];
                const float im=0.5f*(h1[c][size_t(std::min(k-1,i+1))]-h1[c][size_t(std::max(0,i-1))]);
                const double ph=M_PI*(double(i)+0.5); const float cp=float(std::cos(ph)), sp=float(std::sin(ph));
                float v=re*cp-im*sp;
                if(m==PVOC2 && nhist>=2){ const float re2=h2[c][size_t(i)], im2=0.5f*(h2[c][size_t(std::min(k-1,i+1))]-h2[c][size_t(std::max(0,i-1))]);
                    const float c2=float(std::cos(2*ph)), s2=float(std::sin(2*ph)); v=0.5f*(v+(re2*c2-im2*s2)); }
                return v; }
            case FOLD: { const int j=i/2; return x[j]!=0.f? x[j] : 0.f; }
            default: return 0.f;
        }
    }
    // one frame; x = L/R spectra after dequantisation+debias (modified in place)
    // research I/O hooks: LX_DUMP_ALLOC=<file> writes per frame: int32 k, coded, nb; int32 edge[nb+1]; float delta[nb], gl[nb], gr[nb]
    //                     LX_REPLACE=<file>   reads per frame: int32 k; float L[k]; float R[k] and overwrites the spectra (frame-size checked)
    std::vector<uint8_t> holeBuf[2];
    FILE* adump=nullptr; FILE* repl=nullptr; bool io_init=false; uint64_t repl_ok=0, repl_bad=0;
    // zhl/zhr (v0.56): holes from the decoder's integer state (1 hole, 0 coefficient, 2 = use X==0), see decoder_core.
    void process(float* cL,float* cR,int k,int coded,const int* edge,int nb,const float* delta,const float* gl,const float* gr,size_t fi,
                 const uint8_t* zhl=nullptr,const uint8_t* zhr=nullptr){
        lx_tns::current()=lx_tns::P2{};
        if(!io_init){ io_init=true; if(const char* p=std::getenv("LX_DUMP_ALLOC")) adump=std::fopen(p,"wb"); if(const char* p=std::getenv("LX_REPLACE")) repl=std::fopen(p,"rb"); }
        if(adump){ int32_t h[3]={k,coded,nb}; std::fwrite(h,4,3,adump); std::vector<int32_t> e(edge,edge+nb+1); std::fwrite(e.data(),4,e.size(),adump);
            std::fwrite(delta,4,size_t(nb),adump); std::fwrite(gl,4,size_t(nb),adump); std::fwrite(gr,4,size_t(nb),adump); }
        if(repl){ int32_t kk=0; if(std::fread(&kk,4,1,repl)==1){ std::vector<float> a(static_cast<size_t>(kk)),b(static_cast<size_t>(kk)); std::fread(a.data(),4,size_t(kk),repl); std::fread(b.data(),4,size_t(kk),repl);
                if(kk==k){ std::copy(a.begin(),a.end(),cL); std::copy(b.begin(),b.end(),cR); ++repl_ok; } else ++repl_bad; } return; }
        { const lx_efx::Control& xc=lx_efx::control();
          if(xc.mode!=lx_efx::OFF && xc.gen!=efxGen){   // EFX product path: fixed configuration from the stream header
              efxGen=xc.gen; efx=true; on=true; oracle=false; single=ENERGYFILL; group=64; set.clear();
              efq=xc.p.q; efmax=xc.p.max; effill=xc.p.fillmin; efgrp=xc.p.bands; efshape=1; efrel=1.f; efpseudo=1; efstride=1;
              spreadLv.clear(); pfMode=0; efPrev.fill(0); hk=0; nhist=0; sidebits=0; nsel=0; nfill=0;
              for(int& v:tnsPrev) v=0;
              for(auto& r:nmPrev) for(int& v:r) v=0; nTypePrev=0;
              if(xc.p.tns_lo<nb){ auto& tc=lx_tns::config();
                  // v0.55: written only when different; the encoder's analysis decode (second thread) finds the encoder's
                  // own values here and must not write while the quant loop reads them.
                  bool same=tc.lo==xc.p.tns_lo && tc.order==xc.p.tns_order && tc.res==xc.p.tns_res && tc.nsplit==xc.p.tns_nsplit;
                  for(int i=0;i<3;++i) same=same && tc.split[i]==xc.p.tns_split[i];
                  if(!same){ tc.lo=xc.p.tns_lo; tc.order=xc.p.tns_order; tc.res=xc.p.tns_res; tc.nsplit=xc.p.tns_nsplit; for(int i=0;i<3;++i) tc.split[i]=xc.p.tns_split[i]; } } }
          else if(xc.mode==lx_efx::OFF && efx){ efx=false; on=false; } }
        if(!efx) init(); if(!on) return;
        rs=0x9E3779B9u^uint32_t(fi*2654435761u);
        if(!efx && k!=hk) reset_hist(k);   // history only feeds the research predictors, not EFX
        // oracle frame
        lx_efx::Control& xc=lx_efx::control(); const int xmode=efx? xc.mode : 0;
        int ok=0;
        size_t efx_fp=0;
        if(xmode==lx_efx::ANALYSE){ const size_t fp=xc.pos++; efx_fp=fp; if(fp<xc.origL.size()&&int(xc.origL[fp].size())==k){ oL=xc.origL[fp]; oR=xc.origR[fp]; ok=1; } }
        else if(xmode==lx_efx::APPLY){ ok=1; if(int(oL.size())!=k){ oL.assign(size_t(k),0.f); oR.assign(size_t(k),0.f); } }
        if(oracle){ int32_t kk=0; if(std::fread(&kk,4,1,orf)==1){ oL.resize(size_t(kk)); oR.resize(size_t(kk)); std::fread(oL.data(),4,size_t(kk),orf); std::fread(oR.data(),4,size_t(kk),orf); ok=(kk==k); } }
        if(xmode && xc.p.tns_lo<nb){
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
        // v0.56 robust holes (EFX flag): taken from the integer quantiser output, so every ISA path, compiler and the
        // encoder's analysis decode agree; the float residues an FMA leaves there are cleared. Without the flag the
        // float test X==0 of v0.55 (files written before v0.56 decode exactly as before, on the path that wrote them).
        const bool robust=xmode && xc.p.robust && zhl && zhr;
        std::vector<uint8_t> (&hole)[2]=holeBuf;
        for(int c=0;c<2;++c){ hole[c].assign(size_t(k),0);
            if(robust){ const uint8_t* z=c?zhr:zhl; for(int i=0;i<coded;++i){ const uint8_t h=z[i]==2? uint8_t(X[c][i]==0.f) : z[i]; hole[c][size_t(i)]=h; if(h) X[c][i]=0.f; } }
            else for(int i=0;i<coded;++i) hole[c][size_t(i)]=(X[c][i]==0.f); }
        // fill range: band centre >= fillmin; robust files compare exactly in integers (0.5*(lo+hi)*24000/k >= fillmin)
        const int64_t fill_lim=int64_t(std::lround(double(effill)))*int64_t(k);
        auto above_fill=[&](int lo,int hi,double fcg){ return robust? int64_t(lo+hi)*12000>=fill_lim : fcg>=effill; };
#if defined(LXVOXEL_RESEARCH_ENV)
        // research: spectrum before and after EFX per frame, to compare ISA paths (bench: xisa_cmp.py)
        static FILE* xdump=[](){ const char* q=std::getenv("LX_DUMP_XISA"); return q?std::fopen(q,"wb"):nullptr; }();
        struct XisaGuard{ FILE* f; float* X0; float* X1; int k; size_t fi; const lx_efx::Control& xc; uint64_t n0;
            ~XisaGuard(){ if(!f) return; int32_t h[4]={int32_t(fi),k,int32_t(n0),int32_t(xc.nsym)}; std::fwrite(h,4,4,f); std::fwrite(X0,4,size_t(k),f); std::fwrite(X1,4,size_t(k),f); } };
        if(xdump && xmode){ int32_t h[4]={int32_t(fi),k,int32_t(xc.nsym),-1}; std::fwrite(h,4,4,xdump); std::fwrite(cL,4,size_t(k),xdump); std::fwrite(cR,4,size_t(k),xdump); }
        XisaGuard xisa_guard{xmode?xdump:nullptr,cL,cR,k,fi,xc,xc.nsym};
#endif
        if(ok) for(int c=0;c<2;++c) for(int i=0;i<coded;++i) if(X[c][i]!=0.f){ sxo+=double(X[c][i])*O[c][i]; sxx+=double(X[c][i])*X[c][i]; soo+=double(O[c][i])*O[c][i]; }
        const double hz=24000.0/double(k);
        const int ngroups=(nb+group-1)/group; if(prevChoice.size()!=size_t(2*ngroups)) prevChoice.assign(size_t(2*ngroups),0);
        // snapshot of the (unfilled) current spectrum for intra predictors
        std::vector<float> cur[2]; if(!efx){ cur[0].assign(cL,cL+k); cur[1].assign(cR,cR+k); }   // EFX never reads it
        int nTypeF=-1;   // noise map mode 2: kind of noise of this frame, coded at its first use
        uint8_t comask[32]{};   // noise map mode 4: grain positions shared by all bands of the frame
        for(int c=0;c<2;++c){
            if(c>=nch) break;   // v0.57 mono core (nch 1): only L is analysed / coded, the decoder copies it to R
            const float* g=c?gr:gl;
            for(int gi=0;gi<ngroups;++gi){
                const int b0=gi*group, b1=std::min(nb,b0+group);
                if(single==ENERGYFILL){
                    if(!ok) continue;
                    int efBelow=0;   // index of the last coded group below, same frame and channel
                    struct Pend{int lo,hi;double need;}; std::vector<Pend> pend;   // fills that wait for the temporal envelope
                    // group of efgrp ERB bands; one transmitted gain index per group/frame/channel
                    for(int b0e=b0;b0e<b1;b0e+=efgrp){
                        const int b1e=std::min(b1,b0e+efgrp);
                        const int lo=edge[b0e],hi=std::min(edge[b1e],coded); if(lo>=hi) continue;
                        bool direct=true; for(int b=b0e;b<b1e;++b) if(delta[b]<=0.f) direct=false; if(!direct) continue;
                        double Eo=0,Ed=0; int nh=0; for(int i=lo;i<hi;++i){ Eo+=double(O[c][i])*O[c][i]; Ed+=double(X[c][i])*X[c][i]; nh+=hole[c][size_t(i)]; }
                        if(xmode==lx_efx::APPLY) Eo=0;   // decoder: original energy unknown, only the index is used
                        if(xmode!=lx_efx::APPLY && efpseudo){ // encoder-side target from MDCT+MDST pseudo-spectrum (decoder unchanged: it only applies the index)
                            double Po=0,Pd=0; for(int i=lo;i<hi;++i){ const int a=std::max(0,i-1),b2=std::min(k-1,i+1);
                                const double so=0.5*(double(O[c][b2])-O[c][a]), sd=0.5*(double(X[c][b2])-X[c][a]);
                                Po+=double(O[c][i])*O[c][i]+so*so; Pd+=double(X[c][i])*X[c][i]+sd*sd; }
                            if(Pd>1e-20){ Eo=Ed*Po/Pd; } }
                        const int K=int(std::lround(efmax/efq));
                        int idx=0;
                        if(xmode){
                            const int gidx=(c*64+b0e)&127; const int ctx=lx_efx::context(xc.p.ver,efPrev[gidx],efBelow,nh,hi-lo);
                            // all-zero group: reference level = uniform quantisation noise of the band steps (delta^2/12 per bin)
                            const bool empty=(nh==hi-lo); double Eref=Ed;
                            if(empty){ Eref=0; for(int b=b0e;b<b1e;++b){ const int l2=edge[b],h2=std::min(edge[b+1],coded); if(h2>l2) Eref+=double(h2-l2)*double(delta[b])*delta[b]*g[b]*g[b]/12.0; }
                                static const double eoff=std::pow(10.0,envf("LX_EFX_EOFF",-10.f)/10.0); Eref*=eoff; }
                            const double fcg=0.5*(lo+hi)*hz; static const bool allow_empty=envi("LX_EFX_EMPTY",1)!=0; const bool in_fill=above_fill(lo,hi,fcg);
                            const bool can_empty= allow_empty && empty && Eref>1e-30 && in_fill;
                            if(empty && !can_empty) continue;   // no symbol: nothing to scale and no fill allowed here
                            if(xmode==lx_efx::APPLY) idx=xc.get(ctx);
                            else { if(empty){ static FILE* hs=[](){const char* q=std::getenv("LX_EFX_STAT");return q?std::fopen(q,"ab"):nullptr;}(); if(hs){ float v[2]={float(10*std::log10((Eo+1e-30)/Eref)),float(fcg)}; std::fwrite(v,4,2,hs);} }
                                   idx = Eo<1e-20? -xc.K : int(std::lround(std::max(-double(efmax),std::min(double(efmax),10.0*std::log10(Eo/Eref)))/efq));
                                   if(empty && idx<=-xc.K) idx=-xc.K;
                                   idx=std::max(-xc.K,std::min(xc.K,idx)); xc.put(ctx,idx); }
                            efPrev[gidx]=idx; efBelow=idx; ++nsel;
                            if(empty){ if(idx<=-xc.K) continue; }   // -K on an empty group = stay silent
                            else if(idx==0) continue;
                            const double target=Eref*std::pow(10.0,idx*efq/10.0);
                            if((empty || idx>0) && in_fill && nh>0){

                                const double need=target-(empty?0.0:Ed);
                                if(xc.p.tslots>0){ pend.push_back({lo,hi,need}); continue; }
                                std::vector<float> sh(size_t(hi-lo),0.f); double es=0;
                                for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]) continue; const float v=rnd(); sh[size_t(i-lo)]=v; es+=double(v)*v; }
                                if(es>1e-30){ const float sc=float(std::sqrt(need/es)); for(int i=lo;i<hi;++i) if(hole[c][size_t(i)]){ X[c][i]=sh[size_t(i-lo)]*sc; ++nfill; } }
                            } else { const float sc=float(std::pow(10.0,idx*efq/20.0)); for(int i=lo;i<hi;++i) X[c][i]*=sc; }
                            continue;
                        }
                        if(Eo<1e-20) continue;
                        idx = Ed<1e-20? K : int(std::lround(std::max(-double(efmax),std::min(double(efmax),10.0*std::log10(Eo/Ed)))/efq));
                        static thread_local std::map<int,int> heldIdx;
                        if(efstride>1 && (fi%size_t(efstride))!=0){ idx=heldIdx[c*64+b0e]; // held from the last coded frame: no bits
                            if(idx==0) continue;
                            const float sc=float(std::pow(10.0,idx*efq/20.0)); if(Ed>1e-20) for(int i=lo;i<hi;++i) X[c][i]*=sc; continue; }
                        heldIdx[c*64+b0e]=idx;
                        // adaptive cost, context = previous index of this group/channel (clipped)
                        const int gid=c*64+b0e; const int pv=prevChoice.size()>size_t(gid)?0:0; (void)pv;
                        static thread_local std::map<int,int> prevIdx; const int ctx=2000+std::max(-2,std::min(2,prevIdx[gid]));
                        auto& cv=cnt[ctx]; if(cv.size()!=size_t(2*K+1)) cv.assign(size_t(2*K+1),0.5);
                        double tot=0; for(double v:cv) tot+=v; sidebits+=-std::log2(cv[size_t(idx+K)]/tot); cv[size_t(idx+K)]+=1.0; ++nsel; prevIdx[gid]=idx;
                        if(idx==0) continue;
                        const double target=(Ed<1e-20? Eo : Ed*std::pow(10.0,idx*efq/10.0));
                        const double fc=0.5*(lo+hi)*hz;
                        if(idx>0 && fc>=effill && nh>0){
                            // put the missing energy into the holes (shape: 1 noise, 2 fold from half frequency, 3 prev-frame magnitude, 4 fold+noise mix)
                            const double need=(target-Ed)*efrel;
                            std::vector<float> sh(size_t(hi-lo),0.f); double es=0;
                            for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]) continue; float v;
                                if(efshape==1) v=rnd();
                                else if(efshape==2){ const float a=cur[c][size_t(i/2)]; v=a!=0.f? a : 0.3f*rnd()*float(std::sqrt(Ed/std::max(1,hi-lo-nh)+1e-30)); }
                                else if(efshape==3){ v= nhist>=1? std::fabs(h1[c][size_t(i)])*(rnd()<0.f?-1.f:1.f) : rnd(); if(v==0.f) v=0.1f*rnd(); }
                                else { const float a=cur[c][size_t(i/2)]; v=0.5f*a+0.5f*rnd()*float(std::sqrt(Ed/std::max(1,hi-lo-nh)+1e-30)); }
                                sh[size_t(i-lo)]=v; es+=double(v)*v; }
                            if(es>1e-30){ const float sc=float(std::sqrt(need/es)); for(int i=lo;i<hi;++i) if(hole[c][size_t(i)]){ X[c][i]=sh[size_t(i-lo)]*sc; ++nfill; } }
                            if(efrel<1.f){ const float sc=float(std::sqrt((Ed+(target-Ed)*(1.0-efrel))/std::max(Ed,1e-30))); for(int i=lo;i<hi;++i) if(!hole[c][size_t(i)]) X[c][i]*=sc; }
                        } else {
                            if(Ed<1e-20) continue;
                            const float sc=float(std::pow(10.0,idx*efq/20.0)); for(int i=lo;i<hi;++i) X[c][i]*=sc;
                        }
                    }
                    if(xmode && !pend.empty()){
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
                        if(xc.p.nmap<=0){
                        for(const auto& g:pend){ const int W=g.hi-g.lo; y.resize(size_t(W)); xf.resize(size_t(W));
                            for(int t=0;t<W;++t) y[size_t(t)]=rnd()*float(pw[size_t((t*S)/W)]);
                            dct4(y.data(),xf.data(),W);
                            double es=0; for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) es+=double(xf[size_t(i-g.lo)])*xf[size_t(i-g.lo)];
                            if(es>1e-30){ const float sc=float(std::sqrt(g.need/es)); for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]){ X[c][i]=xf[size_t(i-g.lo)]*sc; ++nfill; } } }
                        } else if(xc.p.nmode>=2){
                            // nmode 3: kind 0 = Gaussian noise in the band's time axis (the uniform noise of the other
                            // paths has a too smooth envelope), kind 1 = the same thinned out in time (density nfloor/16)
                            // with stronger single grains. Kind chosen on the spikiness of the original's band envelope.
                            const bool m3=xc.p.nmode>=3, comod=xc.p.nmode==4; const float dens=std::max(1.f,float(xc.p.nfloor))/16.f;
                            auto gauss=[&](){ return 0.5f*(rnd()+rnd()+rnd()+rnd()); };
                            // noise map mode 2: per region one direction bit (tilt inside every group), per frame one bit
                            // for the kind of noise (0 dense, 1 sparse). Both chosen on the original, no trial fills.
                            if(nTypeF<0){
                                int t=0;
                                if(xmode==lx_efx::ANALYSE && m3){   // mean kurtosis of the original's band envelope (DCT-IV of 16 bins)
                                    const int i0=std::max(0,int(effill/hz)); double ks=0; int kn=0; float yi[16], yo[16];
                                    for(int cc=0;cc<nch;++cc) for(int lo=i0;lo+16<=coded;lo+=16){ int n=0; for(int i=lo;i<lo+16;++i) n+=hole[cc][size_t(i)];
                                        if(n<8) continue; for(int i=0;i<16;++i) yi[i]=O[cc][lo+i]; dct4(yi,yo,16);
                                        double m2=0,m4=0; for(int i=0;i<16;++i){ const double e=double(yo[i])*yo[i]; m2+=e; m4+=e*e; }
                                        if(m2>1e-30){ m2/=16; m4/=16; ks+=m4/(m2*m2); ++kn; } }
                                    static const double kthr3=envf("LX_NMAP_KURT3",4.f);
                                    t= kn>0 && ks/kn>kthr3 ? 1 : 0;
                                } else if(xmode==lx_efx::ANALYSE){   // mean normalised kurtosis of the original in the holes above fillmin
                                    const int i0=std::max(0,int(effill/hz)); double ks=0; int kn=0;
                                    for(int cc=0;cc<nch;++cc) for(int lo=i0;lo<coded;lo+=16){ const int hi=std::min(coded,lo+16); double m2=0,m4=0; int n=0;
                                        for(int i=lo;i<hi;++i) if(hole[cc][size_t(i)]){ const double e=double(O[cc][i])*O[cc][i]; m2+=e; m4+=e*e; ++n; }
                                        if(n>=6 && m2>1e-30){ m2/=n; m4/=n; ks+=m4/(m2*m2); ++kn; } }
                                    static const double kthr=envf("LX_NMAP_KURT",6.f);
                                    t= kn>0 && ks/kn>kthr ? 1 : 0;
                                }
                                lx_efx::Model& mt=xc.nmapType[nTypePrev];
                                if(xmode==lx_efx::APPLY) t=xc.get_sym(mt); else xc.put_sym(mt,t);
                                nTypePrev=t; nTypeF=t; ++xc.nmapTypeN[t];
                                if(comod && t==1) for(auto& q:comask) q=uint8_t(rnd()<2.f*dens-1.f);
                            }
                            const int R=xc.p.nmap; const double fl=std::max(double(effill),100.0), lr=std::log(20000.0/fl);
                            auto region=[&](const Pend& g){ const double fc=0.5*(g.lo+g.hi)*hz; return std::max(0,std::min(R-1,int(double(R)*std::log(std::max(fc,fl)/fl)/lr))); };
                            const double tdb=double(xc.p.ntilt)/4.0;
                            for(size_t a=0;a<pend.size();){
                                const int r=region(pend[a]); size_t b=a; while(b<pend.size() && region(pend[b])==r) ++b;
                                int bit=0; const bool dir=xc.p.ntilt>0;
                                if(dir && xmode==lx_efx::ANALYSE){ double sl=0;
                                    for(size_t q=a;q<b;++q){ const Pend& g=pend[q]; const int mid=(g.lo+g.hi)/2; double el=0,eu=0;
                                        for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]){ const double e=double(O[c][i])*O[c][i]; if(i<mid) el+=e; else eu+=e; }
                                        if(el+eu>1e-30) sl+=std::log((eu+1e-9*(el+eu))/(el+1e-9*(el+eu))); }
                                    bit= sl>0 ? 1 : 0; }
                                if(dir){ lx_efx::Model& mm=xc.nmapM[c][r][nmPrev[c][r]];
                                if(xmode==lx_efx::APPLY) bit=xc.get_sym(mm); else xc.put_sym(mm,bit);
                                nmPrev[c][r]=bit; ++xc.nmapBits[bit]; }
                                for(size_t q=a;q<b;++q){ const Pend& g=pend[q]; const int W=g.hi-g.lo; y.resize(size_t(W)); xf.resize(size_t(W));
                                    for(int t=0;t<W;++t) y[size_t(t)]=(m3? gauss() : rnd())*float(pw[size_t((t*S)/W)]);
                                    if(m3 && nTypeF==1){ if(comod){ for(int t=0;t<W;++t) if(!comask[(t*32)/W]) y[size_t(t)]=0.f; }
                                                          else for(int t=0;t<W;++t) if(rnd()>=2.f*dens-1.f) y[size_t(t)]=0.f; }
                                    dct4(y.data(),xf.data(),W);
                                    double es=0;
                                    for(int i=g.lo;i<g.hi;++i){ if(!hole[c][size_t(i)]) continue; float& u=xf[size_t(i-g.lo)];
                                        if(!m3 && nTypeF==1 && rnd()>=-0.5f) u=0.f;
                                        const double x=W>1? double(i-g.lo)/double(W-1) : 0.5;
                                        u*=float(std::pow(10.0,(bit?1.0:-1.0)*tdb/20.0*(2.0*x-1.0))); es+=double(u)*u; }
                                    if(es>1e-30){ const float sc=float(std::sqrt(g.need/es)); for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]){ X[c][i]=xf[size_t(i-g.lo)]*sc; ++nfill; } } }
                                a=b;
                            }
                        } else {
                            // v0.55 noise map (EFX version 5): per region one bit, 0 = noise with the temporal envelope as
                            // above, 1 = structure = the spectrum one octave lower, shifted by half the region's start bin
                            // (spacing of partials kept), plus noise at nfloor/32 of its RMS. Group levels unchanged.
                            const int R=xc.p.nmap; const double fl=std::max(double(effill),100.0), lr=std::log(20000.0/fl);
                            auto region=[&](const Pend& g){ const double fc=0.5*(g.lo+g.hi)*hz; return std::max(0,std::min(R-1,int(double(R)*std::log(std::max(fc,fl)/fl)/lr))); };
                            auto shift_of=[&](int r){ const double fr=fl*std::exp(lr*double(r)/double(R)); return std::max(1,int(fr/hz)/2); };
                            const float nfl=float(xc.p.nfloor)/32.f;
                            std::vector<float> v;
                            auto gen=[&](const Pend& g,int mode){   // candidate values for the holes of g (unscaled), same rnd use on both sides
                                const int W=g.hi-g.lo; v.assign(size_t(W),0.f);
                                if(mode==1){ const int Sr=shift_of(region(g)); double se=0; int n=0;
                                    for(int i=g.lo;i<g.hi;++i){ const int j=i-Sr; if(j>=0){ se+=double(X[c][j])*X[c][j]; ++n; } }
                                    if(se>1e-30){ const float rms=float(std::sqrt(se/std::max(1,n)));
                                        for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]){ const int j=i-Sr; v[size_t(i-g.lo)]=(j>=0? X[c][j] : 0.f)+nfl*rms*rnd(); }
                                        return; } }
                                y.resize(size_t(W)); xf.resize(size_t(W));
                                for(int t=0;t<W;++t) y[size_t(t)]=rnd()*float(pw[size_t((t*S)/W)]);
                                dct4(y.data(),xf.data(),W);
                                for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) v[size_t(i-g.lo)]=xf[size_t(i-g.lo)];
                            };
                            auto scale_of=[&](const Pend& g)->float{ double es=0; for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) es+=double(v[size_t(i-g.lo)])*v[size_t(i-g.lo)];
                                return es>1e-30? float(std::sqrt(g.need/es)) : 0.f; };
                            for(size_t a=0;a<pend.size();){
                                const int r=region(pend[a]); size_t b=a; while(b<pend.size() && region(pend[b])==r) ++b;
                                int bit=0; const uint32_t rs0=rs;
                                if(xmode==lx_efx::ANALYSE){
                                    const int lo=pend[a].lo, hi=pend[b-1].hi; double dist[2]={0,0};
                                    for(int mode=0;mode<2;++mode){
                                        rs=rs0; std::vector<float> Z(X[c]+lo,X[c]+hi);
                                        for(size_t q=a;q<b;++q){ const Pend& g=pend[q]; gen(g,mode); const float sc=scale_of(g);
                                            for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]) Z[size_t(i-lo)]=v[size_t(i-g.lo)]*sc; }
                                        double mx=0; for(int i=lo;i<hi;++i) mx=std::max(mx,double(O[c][i])*O[c][i]);
                                        for(int i=lo+1;i<hi-1;++i){ if(!hole[c][size_t(i)]) continue;
                                            const double so=0.5*(double(O[c][i+1])-O[c][i-1]), sz=0.5*(double(Z[size_t(i+1-lo)])-Z[size_t(i-1-lo)]);
                                            const double po=double(O[c][i])*O[c][i]+so*so, pz=double(Z[size_t(i-lo)])*Z[size_t(i-lo)]+sz*sz;
                                            const double d=10.0*std::log10((pz+mx*1e-7+1e-30)/(po+mx*1e-7+1e-30)); dist[mode]+=d*d; }
                                    }
                                    static const double thr=envf("LX_NMAP_THR",1.f);
                                    bit = dist[1] < thr*dist[0] ? 1 : 0;
                                    rs=rs0;
                                }
                                lx_efx::Model& mm=xc.nmapM[c][r][nmPrev[c][r]];
                                if(xmode==lx_efx::APPLY) bit=xc.get_sym(mm); else xc.put_sym(mm,bit);
                                nmPrev[c][r]=bit; ++xc.nmapBits[bit];
                                for(size_t q=a;q<b;++q){ const Pend& g=pend[q]; gen(g,bit); const float sc=scale_of(g);
                                    if(sc>0.f) for(int i=g.lo;i<g.hi;++i) if(hole[c][size_t(i)]){ X[c][i]=v[size_t(i-g.lo)]*sc; ++nfill; } }
                                a=b;
                            }
                        }
                    }
                    // spreading stage (Opus-like 'spread' decision, one symbol per frame & channel, encoder-chosen):
                    // in every direct band >= LX_SPREAD_FMIN move a fraction of the band energy into its holes.
                    if(!spreadLv.empty()){
                        const int lo0=[&](){ for(int b=0;b<nb;++b) if(0.5*(edge[b]+edge[b+1])*hz>=spfmin) return edge[b]; return coded; }();
                        if(lo0<coded){
                            auto lsd=[&](const float* Y)->double{ double acc=0; int n=0; double mx=0; for(int i=lo0;i<coded;++i) mx=std::max(mx,double(O[c][i])*O[c][i]);
                                for(int i=std::max(lo0,1);i<coded-1;++i){ const double so=0.5*(double(O[c][i+1])-O[c][i-1]), sy=0.5*(double(Y[i+1])-Y[i-1]);
                                    const double po=double(O[c][i])*O[c][i]+so*so, py=double(Y[i])*Y[i]+sy*sy; if(po<mx*1e-6) continue;
                                    const double d=10*std::log10((py+mx*1e-7)/(po+mx*1e-7)); acc+=d*d; ++n; } return n? acc/n : 0.0; };
                            std::vector<std::vector<float>> cand(spreadLv.size());
                            for(size_t li=0;li<spreadLv.size();++li){
                                cand[li].assign(X[c],X[c]+k); const float lv=spreadLv[li]; if(lv<=0.f) continue;
                                for(int b=0;b<nb;++b){ const int lo=std::max(edge[b],lo0),hi=std::min(edge[b+1],coded); if(lo>=hi||delta[b]<=0.f) continue;
                                    double E=0,eh=0; int nh=0; std::vector<float> sh(size_t(hi-lo),0.f);
                                    for(int i=lo;i<hi;++i){ E+=double(cand[li][size_t(i)])*cand[li][size_t(i)]; if(hole[c][size_t(i)]){ ++nh;
                                        float v= nhist>=1&&h1[c][size_t(i)]!=0.f? std::fabs(h1[c][size_t(i)])*(rnd()<0.f?-1.f:1.f) : rnd(); sh[size_t(i-lo)]=v; eh+=double(v)*v; } }
                                    if(nh==0||E<1e-30||eh<1e-30) continue;
                                    const double frac=lv*double(nh)/double(hi-lo); const float keep=float(std::sqrt(1.0-frac)), sc=float(std::sqrt(frac*E/eh));
                                    for(int i=lo;i<hi;++i){ if(hole[c][size_t(i)]) cand[li][size_t(i)]=sh[size_t(i-lo)]*sc; else cand[li][size_t(i)]*=keep; } }
                            }
                            size_t best=0; if(spreadOracle){ double bd=lsd(cand[0].data()); for(size_t li=1;li<cand.size();++li){ const double d=lsd(cand[li].data()); if(d<bd){bd=d;best=li;} } }
                            else best=spreadLv.size()-1;
                            if(spreadOracle){ const int ctx=3000+c*10+spPrev[c]; auto& cv=cnt[ctx]; if(cv.size()!=spreadLv.size()) cv.assign(spreadLv.size(),0.5);
                                double tot=0; for(double v:cv) tot+=v; sidebits+=-std::log2(cv[best]/tot); cv[best]+=1.0; spPrev[c]=int(best); spHist[best]++; }
                            for(int i=lo0;i<coded;++i) X[c][i]=cand[best][size_t(i)];
                        }
                    }
                    // predictor fill stage (LX_PFILL=<mode>): holes in direct bands >= LX_PFILL_FMIN get rho*prediction,
                    // clamped to clamp*delta*gain. LX_PFILL_ORACLE=1: one on/off symbol per frame & channel chosen by the
                    // encoder (log-spectral distance on the pseudo-spectrum), adaptively coded; 0: always on (no side info).
                    if(pfMode>0){
                        const int lo0=[&](){ for(int b=0;b<nb;++b) if(0.5*(edge[b]+edge[b+1])*hz>=pfFmin) return edge[b]; return coded; }();
                        if(lo0<coded){
                            std::vector<float> Y(X[c],X[c]+k);
                            for(int b=0;b<nb;++b){ const int lo=std::max(edge[b],lo0),hi=std::min(edge[b+1],coded); if(lo>=hi||delta[b]<=0.f) continue;
                                const float lvl=delta[b]*g[b]; const float cl=clamp>0.f? clamp*lvl : 1e30f;
                                for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]) continue; float v=rho*predict(pfMode,c,i,k,cur[c].data(),lvl); if(pfMode!=NOISE) v=std::max(-cl,std::min(cl,v)); Y[size_t(i)]=v; } }
                            bool on=true;
                            if(pfOracle){
                                auto lsd=[&](const float* Z)->double{ double acc=0; int n=0; double mx=0; for(int i=lo0;i<coded;++i) mx=std::max(mx,double(O[c][i])*O[c][i]);
                                    for(int i=std::max(lo0,1);i<coded-1;++i){ const double so=0.5*(double(O[c][i+1])-O[c][i-1]), sz=0.5*(double(Z[i+1])-Z[i-1]);
                                        const double po=double(O[c][i])*O[c][i]+so*so, pz=double(Z[i])*Z[i]+sz*sz; if(po<mx*1e-6) continue;
                                        const double d=10*std::log10((pz+mx*1e-7)/(po+mx*1e-7)); acc+=d*d; ++n; } return n? acc/n : 0.0; };
                                on = lsd(Y.data()) < lsd(X[c]);
                                const int ctx=4000+c*10+pfPrev[c]; auto& cv=cnt[ctx]; if(cv.size()!=2) cv.assign(2,0.5);
                                sidebits+=-std::log2(cv[on?1:0]/(cv[0]+cv[1])); cv[on?1:0]+=1.0; pfPrev[c]=on; pfOn[on]++;
                            }
                            if(on) for(int i=lo0;i<coded;++i){ if(X[c][i]!=Y[size_t(i)]) ++nfill; X[c][i]=Y[size_t(i)]; }
                        }
                    }
                    continue;
                }
                if(single>=SIGNRES && set.empty()){
                    if(!ok) continue;
                    for(int b=b0;b<b1;++b){
                        const int lo=edge[b],hi=std::min(edge[b+1],coded); if(lo>=hi||delta[b]<=0.f) continue;
                        const double fc=0.5*(lo+hi)*hz; if(fc<fmin||fc>=fmax) continue;
                        int nz=0; for(int i=lo;i<hi;++i) nz+=!hole[c][size_t(i)];
                        if(gate==1&&nz==0) continue;
                        const float lvl=delta[b]*g[b];
                        for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]) continue;
                            const float o=O[c][i];
                            if(single==SIGNRES){
                                const int sig=std::fabs(o)>=tau*lvl;
                                sidebits+=bitcost(1000+c*64+b,sig); ++nsel;
                                if(sig){ sidebits+=1.0; X[c][i]=(o<0.f?-rho:rho)*lvl; ++nfill; }
                            } else { sidebits+=1.0; ++nsel; X[c][i]=(o<0.f?-rho:rho)*lvl*std::min(1.f,std::fabs(o)/std::max(lvl,1e-30f)>tau?1.f:0.5f); ++nfill; }
                        }
                    }
                    continue;
                }
                // candidate modes
                std::vector<int> cands; if(oracle&&ok&&!set.empty()) cands=set; else cands={single};
                int best=0; double bestErr=0.0; bool any=false;
                std::vector<double> errs(cands.size(),0.0);
                std::vector<std::vector<float>> fills(cands.size());
                for(size_t ci=0;ci<cands.size();++ci){
                    const int m=cands[ci]; std::vector<float>& F=fills[ci]; F.assign(size_t(k),0.f);
                    double e=0.0, eo=0.0, ef=0.0;
                    for(int b=b0;b<b1;++b){
                        const int lo=edge[b],hi=std::min(edge[b+1],coded); if(lo>=hi||delta[b]<=0.f) continue;
                        const double fc=0.5*(lo+hi)*hz; if(fc<fmin||fc>=fmax) continue;
                        int nz=0; for(int i=lo;i<hi;++i) nz+=!hole[c][size_t(i)];
                        if(gate==1&&nz==0) continue;
                        if(gate==2){ const float r=relX[c][size_t(b)]>0.f? relE[c][size_t(b)]/relX[c][size_t(b)] : 1.f; if(10.f*std::log10(std::max(r,1e-9f)) > -gthr) continue; }
                        const float lvl=delta[b]*g[b]; const float cl=clamp>0.f? clamp*lvl : 1e30f;
                        for(int i=lo;i<hi;++i){ if(!hole[c][size_t(i)]) continue;
                            float v=m? rho*predict(m,c,i,k,cur[c].data(),lvl) : 0.f;
                            if(m!=NOISE) v=std::max(-cl,std::min(cl,v));
                            F[size_t(i)]=v;
                            if(oracle&&ok){ const double o=O[c][i]; e+=(o-v)*(o-v); eo+=o*o; ef+=double(v)*v; }
                        }
                    }
                    if(oracle&&ok){ errs[ci]= crit==0? e : (std::fabs(std::log10((ef+1e-12)/(eo+1e-12)))*eo + 0.25*e); }
                }
                if(oracle&&ok){
                    // index of NONE in set (if present) as reference
                    double eNone=-1; for(size_t ci=0;ci<cands.size();++ci) if(cands[ci]==0) eNone=errs[ci];
                    best=0; bestErr=errs[0];
                    for(size_t ci=1;ci<cands.size();++ci){ const double thr=(cands[ci]!=0&&eNone>=0)? std::min(bestErr,eNone*(1.0-bias)) : bestErr; if(errs[ci]<thr){best=int(ci);bestErr=errs[ci];} }
                    // adaptive cost of the choice symbol (context: previous choice of this group/channel)
                    const int ctx=prevChoice[size_t(c*ngroups+gi)]; auto& cv=cnt[ctx]; if(cv.size()!=cands.size()) cv.assign(cands.size(),0.5);
                    double tot=0; for(double v:cv) tot+=v; sidebits+=-std::log2(cv[size_t(best)]/tot); cv[size_t(best)]+=1.0; ++nsel;
                    prevChoice[size_t(c*ngroups+gi)]=best; any=true;
                } else { best=0; any=true; }
                if(any && cands[size_t(best)]!=0){ const auto& F=fills[size_t(best)]; for(int b=b0;b<b1;++b){ const int lo=edge[b],hi=std::min(edge[b+1],coded); for(int i=lo;i<hi;++i) if(hole[c][size_t(i)] && F[size_t(i)]!=0.f){ X[c][i]=F[size_t(i)]; ++nfill; } } }
            }
            // update reliability (AR2 on non-zero coefficients) and NLMS weights, history (research paths only)
            if(!efx){
            for(int b=0;b<nb;++b){ const int lo=edge[b],hi=std::min(edge[b+1],coded); float e=0,xx=0;
                for(int i=lo;i<hi;++i){ if(hole[c][size_t(i)]) continue; const float p=nhist>=2? w1[c][size_t(i)]*h1[c][size_t(i)]+w2[c][size_t(i)]*h2[c][size_t(i)] : 0.f; const float xv=cur[c][size_t(i)]; e+=(xv-p)*(xv-p); xx+=xv*xv; }
                relE[c][size_t(b)]=0.8f*relE[c][size_t(b)]+0.2f*e; relX[c][size_t(b)]=0.8f*relX[c][size_t(b)]+0.2f*xx; }
            for(int i=0;i<k;++i){
                const float xv=X[c][i];
                if(!hole[c][size_t(i)] && nhist>=1){ // NLMS on reliably decoded coefficients
                    const float a=h1[c][size_t(i)], b=h2[c][size_t(i)], d=h3[c][size_t(i)];
                    pe[c][size_t(i)]=0.9f*pe[c][size_t(i)]+0.1f*(a*a+b*b+d*d)+1e-12f;
                    const float p=w1[c][size_t(i)]*a+w2[c][size_t(i)]*b+w3[c][size_t(i)]*d; const float err=xv-p; const float st=mu/pe[c][size_t(i)];
                    w1[c][size_t(i)]+=st*err*a; w2[c][size_t(i)]+=st*err*b; w3[c][size_t(i)]+=st*err*d;
                    w1[c][size_t(i)]=std::max(-2.f,std::min(2.f,w1[c][size_t(i)])); w2[c][size_t(i)]=std::max(-1.f,std::min(1.f,w2[c][size_t(i)])); w3[c][size_t(i)]=std::max(-1.f,std::min(1.f,w3[c][size_t(i)]));
                }
                h3[c][size_t(i)]=h2[c][size_t(i)]; h2[c][size_t(i)]=h1[c][size_t(i)]; h1[c][size_t(i)]=xv;
            }
            }
        }
        nhist=std::min(nhist+1,3);
    }
};
inline State& state(){ static State s; return s; }
// research: entropy of the per-band scale symbols as coded (static-model lower bound incl. 0.5*log2(n) per used symbol)
struct ScaleStats { std::array<uint64_t,256> h{}; uint64_t n=0; void add(uint8_t s){ ++h[s]; ++n; }
    ~ScaleStats(){ if(!std::getenv("LX_SCALE_STATS")||!n) return; double b=0; int used=0; for(auto c:h) if(c){ b+=-double(c)*std::log2(double(c)/double(n)); ++used; }
        std::fprintf(stderr,"scale_symbols %llu scale_bits %.1f model_bits %.1f\n",(unsigned long long)n,b,0.5*used*std::log2(double(n)+1)); } };
inline ScaleStats& scale_stats(){ static ScaleStats s; return s; }
struct BitStats { std::array<uint64_t,11> b{}; uint64_t nsf=0;
    void add(size_t a0,size_t a1,size_t a2,size_t a3,size_t a4,size_t a5,size_t a6,size_t a7,size_t a8,size_t a9,size_t tot){ size_t v[11]={a0,a1,a2,a3,a4,a5,a6,a7,a8,a9,tot}; for(int i=0;i<11;++i) b[size_t(i)]+=v[i]; ++nsf; }
    ~BitStats(){ if(!std::getenv("LX_BITSTATS")) return; const char* n[11]={"side","block","sfc+ac","scale+sideinfo_rans","lr_rans","class_rans","mag_rans","scale_raw","lr_raw","mag_raw","payload_total"};
        std::fprintf(stderr,"bitstats superframes %llu",(unsigned long long)nsf); for(int i=0;i<11;++i) std::fprintf(stderr," %s=%llu",n[i],(unsigned long long)(b[size_t(i)]*8)); std::fprintf(stderr,"\n"); } };
inline BitStats& bitstats(){ static BitStats s; return s; }
}
