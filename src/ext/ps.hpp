#pragma once
// LX-VOXEL parametric stereo (PS) for the mono core (since v0.57) and, from band `first` up, for the hybrid (v0.59).
//
// Carried as binary metadata entry 0x201 in the .vox trailer (like EFX, entry 0x200). The core (header flag 0x0800)
// codes only M = (L+R)/2; after the core decode the decoder rebuilds L and R from M in an STFT (1024-point sine
// window = sqrt-Hann, hop 512, analysis and synthesis) with, per band and parameter frame:
//   IID  level ratio L/R in dB (steps of iid_step dB, +-iid_max steps)
//   ICC  normalised correlation of L and R (ICC_LEVELS levels from 1 down to 0; optional)
// Upmix, keeping L+R = 2M:   L = a M + b D,   R = (2-a) M - b D,
//   r = 10^(IID/20), c = r + 1/r + 2 rho,  a = 1 + (r - 1/r)/c,  b = sqrt(max(0, 4r/c - a^2)),
//   D = decorrelated M: the STFT frame `delay` hops earlier with a fixed pseudo-random phase per bin, never louder
//   than M in the band (no echo after attacks).
// For a source panned with gains (gl, gr) and rho = 1 this gives L = gl s, R = gr s exactly; for uncorrelated L/R of
// equal level L = M + D, R = M - D. Parameters are estimated on the original from L/R covariances that are smoothed
// with a triangular window over time (and optionally over neighbouring bands), quantised with hysteresis (a small
// change keeps the previous index) and coded as time deltas with an adaptive range coder (context: size of the delta
// of the band below in the same frame). Parameter frame j sits at hop j*phop; the decoder interpolates linearly.
// Decoders without PS output the mono core (L = R = M).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "ext/efx.hpp"   // lx_efx::RangeEnc / RangeDec

namespace lx_ps {

constexpr int N=1024, H=512, NBIN=N/2+1, NB_MAX=32, ICC_LEVELS=8, VERSION=1;
inline float icc_value(int i){ static const float t[ICC_LEVELS]={1.f,0.93f,0.83f,0.70f,0.55f,0.38f,0.19f,0.f}; return t[std::clamp(i,0,ICC_LEVELS-1)]; }

struct Params {
    int nb=20;          // bands
    int phop=4;         // hops per parameter frame (4 = 43 ms)
    float iid_step=2.5f;   // dB
    int iid_max=12;     // +-steps
    bool icc=true;      // ICC + decorrelator
    int delay=3;        // decorrelator delay in hops (1..3)
    int first=0;        // first PS band; below it the decoded L/R pass unchanged (hybrid with a stereo core there)
    // encoder only
    float hyst=0.25f;   // extra margin (in steps) before an index changes
    float tsm=0.5f;     // half width of the triangular time window in parameter frames
    float fsm=0.0f;     // weight of each neighbouring band in the covariance (frequency smoothing)
};

// Band edges in bins: equal steps on the ERB-rate scale, at least 3 bins per band.
inline void band_edges(int nb,int* e){
    auto erb=[](double f){ return 21.4*std::log10(1.0+0.00437*f); };
    auto inv=[](double E){ return (std::pow(10.0,E/21.4)-1.0)/0.00437; };
    const double emax=erb(24000.0), hz=48000.0/N;
    e[0]=0;
    for(int b=1;b<nb;++b){
        int k=int(std::lround(inv(emax*double(b)/double(nb))/hz));
        k=std::max(k,e[b-1]+3); e[b]=std::min(k,NBIN-3*(nb-b));
    }
    e[nb]=NBIN;
}

// Radix-2 complex FFT of size N (forward e^{-i}, inverse e^{+i}, unscaled).
struct Fft {
    std::vector<std::complex<float>> w; std::vector<int> rev;
    Fft(): w(N/2), rev(N){
        for(int i=0;i<N/2;++i){ const double a=-2.0*M_PI*double(i)/double(N); w[size_t(i)]={float(std::cos(a)),float(std::sin(a))}; }
        int lg=0; while((1<<lg)<N) ++lg;
        for(int i=0;i<N;++i){ int r=0; for(int b=0;b<lg;++b) if(i&(1<<b)) r|=1<<(lg-1-b); rev[size_t(i)]=r; }
    }
    void run(std::complex<float>* x,bool inverse) const {
        for(int i=0;i<N;++i){ const int r=rev[size_t(i)]; if(r>i) std::swap(x[i],x[r]); }
        for(int len=2;len<=N;len<<=1){
            const int half=len>>1, step=N/len;
            for(int s=0;s<N;s+=len) for(int j=0;j<half;++j){
                std::complex<float> t=w[size_t(j*step)]; if(inverse) t=std::conj(t);
                const std::complex<float> u=x[s+j], v=x[s+j+half]*t;
                x[s+j]=u+v; x[s+j+half]=u-v;
            }
        }
    }
};
inline const Fft& fft(){ static const Fft f; return f; }
inline const std::vector<float>& window(){ static const std::vector<float> w=[](){ std::vector<float> v(N); for(int n=0;n<N;++n) v[size_t(n)]=float(std::sin(M_PI*(double(n)+0.5)/double(N))); return v; }(); return w; }
inline size_t hops(size_t ns){ return ns? (ns-1)/H+2 : 0; }   // frame h covers samples [h*H-H, h*H+H)
inline size_t pframes(size_t nh,int phop){ return nh? (nh-1)/size_t(phop)+2 : 0; }

// v0.60: tonality of a whole file in dB: -10 log10 of the spectral flatness of the mid signal between 100 Hz and
// 4 kHz, per 1024-sample frame (hop 1024), averaged in dB with the frame power as weight; frames more than 60 dB
// below the loudest one are left out. Noise gives about 2.5 dB, music 5..16 dB, sustained synthetic tones 19 dB and more.
inline float tonality_db(const float* lr,size_t ns){
    if(ns<size_t(N)) return 0.f;
    const auto& win=window(); std::vector<std::complex<float>> z(N);
    const int k0=3, k1=85;   // 100 Hz .. 4 kHz at 46.875 Hz per bin
    std::vector<double> e, t; const size_t nfr=(ns-size_t(N))/size_t(N)+1; e.reserve(nfr); t.reserve(nfr);
    for(size_t f=0;f<nfr;++f){
        const size_t s0=f*size_t(N);
        for(int n=0;n<N;++n){ const size_t i=2*(s0+size_t(n)); z[size_t(n)]={0.5f*(lr[i]+lr[i+1])*win[size_t(n)],0.f}; }
        fft().run(z.data(),false);
        double sl=0.0, sp=0.0;
        for(int k=k0;k<=k1;++k){ const double p=double(std::norm(z[size_t(k)]))+1e-30; sl+=std::log(p); sp+=p; }
        const double m=sp/double(k1-k0+1);
        e.push_back(m); t.push_back(-10.0*(sl/double(k1-k0+1)-std::log(m))/std::log(10.0));
    }
    double mx=0.0; for(double v:e) mx=std::max(mx,v);
    double sw=0.0, st=0.0; for(size_t i=0;i<e.size();++i) if(e[i]>mx*1e-6){ sw+=e[i]; st+=e[i]*t[i]; }
    return sw>0.0? float(st/sw) : 0.f;
}

// Spectra of two real channels with one complex FFT: z = a + i b.
inline void stft2(const float* x,size_t stride,size_t ns,size_t h,int cha,int chb,std::complex<float>* A,std::complex<float>* B){
    static thread_local std::vector<std::complex<float>> z(N);
    const auto& win=window(); const int64_t s0=int64_t(h)*H-H;
    for(int n=0;n<N;++n){ const int64_t t=s0+n; float a=0.f,b=0.f;
        if(t>=0 && t<int64_t(ns)){ a=x[size_t(t)*stride+size_t(cha)]; b=chb>=0? x[size_t(t)*stride+size_t(chb)] : 0.f; }
        z[size_t(n)]={a*win[size_t(n)],b*win[size_t(n)]}; }
    fft().run(z.data(),false);
    for(int k=0;k<NBIN;++k){ const std::complex<float> zk=z[size_t(k)], zn=std::conj(z[size_t((N-k)&(N-1))]);
        A[k]=0.5f*(zk+zn); B[k]=std::complex<float>(0.f,-0.5f)*(zk-zn); }
}

// Adaptive frequency model with fast learning (tot stays below 2^15 for the range coder).
struct Model {
    std::vector<uint32_t> f; uint32_t tot=0;
    void init(int n){ f.assign(size_t(n),1); tot=uint32_t(n); }
    void update(int s){ f[size_t(s)]+=24; tot+=24; if(tot>(1u<<15)){ tot=0; for(auto& v:f){ v=(v+1)/2; tot+=v; } } }
    uint32_t cum(int s) const { uint32_t c=0; for(int i=0;i<s;++i) c+=f[size_t(i)]; return c; }
};
inline void put(lx_efx::RangeEnc& e,Model& m,int s){ e.encode(m.cum(s),m.f[size_t(s)],m.tot); m.update(s); }
inline int get(lx_efx::RangeDec& d,Model& m){ const uint32_t v=d.get_freq(m.tot); uint32_t c=0; int s=0; const int n=int(m.f.size());
    for(;s<n-1;++s){ if(c+m.f[size_t(s)]>v) break; c+=m.f[size_t(s)]; } d.decode(c,m.f[size_t(s)]); m.update(s); return s; }

struct Coder {   // delta coding of the index planes, shared by encoder and decoder
    Model iid[3], icc[3]; int ai=0, ac=0;
    void init(const Params& p){ ai=2*p.iid_max; ac=ICC_LEVELS-1; for(auto& m:iid) m.init(2*ai+1); for(auto& m:icc) m.init(2*ac+1); }
};
constexpr int HEADER_BYTES=12;

struct Stats { size_t frames=0, bytes=0; double iid_bits=0, icc_bits=0; };

// Encoder: interleaved stereo original -> trailer payload.
inline std::vector<uint8_t> analyse(const float* lr,size_t ns,const Params& p,Stats* st=nullptr){
    if(p.nb<2 || p.nb>NB_MAX || p.phop<1 || p.phop>64 || p.iid_max<1 || p.iid_max>30) throw std::runtime_error("bad PS parameters");
    int e[NB_MAX+1]; band_edges(p.nb,e);
    const size_t nh=hops(ns), nj=pframes(nh,p.phop), nb=size_t(p.nb);
    std::vector<double> PL(nh*nb), PR(nh*nb), XR(nh*nb);
    std::vector<std::complex<float>> A(NBIN), B(NBIN);
    for(size_t h=0;h<nh;++h){
        stft2(lr,2,ns,h,0,1,A.data(),B.data());
        for(int b=0;b<p.nb;++b){ double pl=0,pr=0,xr=0;
            for(int k=e[b];k<e[b+1];++k){ pl+=std::norm(A[size_t(k)]); pr+=std::norm(B[size_t(k)]); xr+=double(A[size_t(k)].real())*B[size_t(k)].real()+double(A[size_t(k)].imag())*B[size_t(k)].imag(); }
            PL[h*nb+size_t(b)]=pl; PR[h*nb+size_t(b)]=pr; XR[h*nb+size_t(b)]=xr; }
    }
    std::vector<int> qi(nj*nb,0), qc(nj*nb,0);
    const double W=std::max(1.0,double(p.tsm)*double(p.phop));
    std::vector<double> sl(nb), sr(nb), sx(nb);
    for(size_t j=0;j<nj;++j){
        const double c=double(j)*double(p.phop);
        const int64_t h0=std::max<int64_t>(0,int64_t(std::ceil(c-W))), h1=std::min<int64_t>(int64_t(nh)-1,int64_t(std::floor(c+W)));
        std::fill(sl.begin(),sl.end(),0.0); std::fill(sr.begin(),sr.end(),0.0); std::fill(sx.begin(),sx.end(),0.0);
        for(int64_t h=h0;h<=h1;++h){ const double w=1.0-std::abs(double(h)-c)/(W+1.0);
            for(size_t b=0;b<nb;++b){ sl[b]+=w*PL[size_t(h)*nb+b]; sr[b]+=w*PR[size_t(h)*nb+b]; sx[b]+=w*XR[size_t(h)*nb+b]; } }
        for(size_t b=0;b<nb;++b){
            double l=sl[b], r=sr[b], x=sx[b];
            if(p.fsm>0.f){ for(int d=-1;d<=1;d+=2){ const int64_t o=int64_t(b)+d; if(o<0||o>=int64_t(nb)) continue; l+=p.fsm*sl[size_t(o)]; r+=p.fsm*sr[size_t(o)]; x+=p.fsm*sx[size_t(o)]; } }
            const int pi=j?qi[(j-1)*nb+b]:0, pc=j?qc[(j-1)*nb+b]:0;
            if(l+r<1e-7){ qi[j*nb+b]=pi; qc[j*nb+b]=pc; continue; }   // silence (below about -120 dBFS): keep
            const double floor=1e-6*(l+r)+1e-12;
            const double v=10.0*std::log10((l+floor)/(r+floor))/double(p.iid_step);
            int q=int(std::lround(v)); if(std::abs(v-double(pi))<0.5+double(p.hyst)) q=pi;
            qi[j*nb+b]=std::clamp(q,-p.iid_max,p.iid_max);
            if(p.icc){
                const double rho=std::clamp(x/std::sqrt(l*r+1e-30),0.0,1.0);
                // nearest level, with hysteresis measured in half the distance to the neighbouring level
                int best=0; double bd=1e9; for(int i=0;i<ICC_LEVELS;++i){ const double d=std::abs(rho-icc_value(i)); if(d<bd){ bd=d; best=i; } }
                if(best!=pc){ const double dp=std::abs(rho-icc_value(pc)); const double gap=std::abs(icc_value(pc)-icc_value(best));
                    if(dp-bd<double(p.hyst)*gap) best=pc; }
                qc[j*nb+b]=best;
            }
        }
    }
    lx_efx::RangeEnc enc; Coder cd; cd.init(p);
    double bi=0, bc=0;
    // version 2 (v0.59, hybrid): bands below `first` carry real stereo in the core and are not coded
    const size_t fb=size_t(std::clamp(p.first,0,p.nb));
    auto cost=[](const Model& m,int s){ return -std::log2(double(m.f[size_t(s)])/double(m.tot)); };
    for(size_t j=0;j<nj;++j){
        int below=0;
        for(size_t b=fb;b<nb;++b){ const int d=qi[j*nb+b]-(j?qi[(j-1)*nb+b]:0); Model& m=cd.iid[std::min(2,std::abs(below))];
            bi+=cost(m,d+cd.ai); put(enc,m,d+cd.ai); below=d; }
        if(p.icc){ below=0;
            for(size_t b=fb;b<nb;++b){ const int d=qc[j*nb+b]-(j?qc[(j-1)*nb+b]:0); Model& m=cd.icc[std::min(2,std::abs(below))];
                bc+=cost(m,d+cd.ac); put(enc,m,d+cd.ac); below=d; } }
    }
    std::vector<uint8_t> body=enc.finish();
    std::vector<uint8_t> out(HEADER_BYTES,0);
    out[0]=uint8_t(fb>0?2:VERSION); out[1]=uint8_t(p.nb); out[2]=uint8_t(p.phop); out[3]=uint8_t(std::lround(p.iid_step*4.f));
    out[4]=uint8_t(p.iid_max); out[5]=uint8_t((p.icc?1u:0u)|(unsigned(std::clamp(p.delay,1,3))<<1)); out[6]=uint8_t(std::clamp(p.first,0,p.nb));
    const uint32_t nj32=uint32_t(nj); std::memcpy(&out[8],&nj32,4);
    out.insert(out.end(),body.begin(),body.end());
    if(st){ st->frames=nj; st->bytes=out.size(); st->iid_bits=bi; st->icc_bits=bc; }
    return out;
}

// Hybrid encoder (v0.59): keep the side signal S = (L-R)/2 only below bin kcut, so the stereo core codes real stereo
// there and PS takes over from the band that starts at kcut. Same sqrt-Hann STFT as the PS (perfect reconstruction
// with 50 % overlap when nothing is removed).
inline int bin_of_band(int nb,int b){ int e[NB_MAX+1]; band_edges(nb,e); return e[std::clamp(b,0,nb)]; }
inline void lowpass_side(float* lr,size_t ns,int kcut){
    const size_t nh=hops(ns);
    std::vector<float> s(ns), out(ns+size_t(N),0.f);
    for(size_t t=0;t<ns;++t) s[t]=0.5f*(lr[2*t]-lr[2*t+1]);
    std::vector<std::complex<float>> A(NBIN), B(NBIN), z(N);
    const auto& win=window(); const float inv=1.f/float(N);
    for(size_t h=0;h<nh;++h){
        stft2(s.data(),1,ns,h,0,-1,A.data(),B.data());
        for(int k=0;k<N;++k) z[size_t(k)]=0.f;
        for(int k=0;k<std::min(kcut,NBIN);++k){ z[size_t(k)]=A[size_t(k)]; if(k>0 && k<N/2) z[size_t(N-k)]=std::conj(A[size_t(k)]); }
        fft().run(z.data(),true);
        const int64_t s0=int64_t(h)*H-H;
        for(int n=0;n<N;++n){ const int64_t t=s0+n; if(t<0 || t>=int64_t(ns)) continue; out[size_t(t)]+=z[size_t(n)].real()*win[size_t(n)]*inv; }
    }
    for(size_t t=0;t<ns;++t){ const float m=0.5f*(lr[2*t]+lr[2*t+1]); lr[2*t]=m+out[t]; lr[2*t+1]=m-out[t]; }
}

// Decoder: upmix of the decoded mono core (interleaved stereo, L = R) in place. Throws on a malformed payload.
inline void apply(const std::vector<uint8_t>& pl,float* lr,size_t ns){
    if(pl.size()<size_t(HEADER_BYTES) || (pl[0]!=1 && pl[0]!=2)) throw std::runtime_error("unsupported PS extension");
    Params p; p.nb=pl[1]; p.phop=pl[2]; p.iid_step=float(pl[3])/4.f; p.iid_max=pl[4]; p.icc=(pl[5]&1u)!=0; p.delay=std::clamp(int((pl[5]>>1)&3u),1,3);
    p.first=std::min<int>(pl[6],p.nb);
    const size_t fb=pl[0]==2? size_t(p.first) : 0;   // version 2: bands below first are not coded
    uint32_t nj32=0; std::memcpy(&nj32,&pl[8],4);
    if(p.nb<2 || p.nb>NB_MAX || p.phop<1 || p.iid_max<1 || p.iid_max>30 || p.iid_step<=0.f) throw std::runtime_error("bad PS extension");
    const size_t nh=hops(ns), nj=pframes(nh,p.phop), nb=size_t(p.nb);
    if(nj32!=nj) throw std::runtime_error("PS extension does not match the stream length");
    int e[NB_MAX+1]; band_edges(p.nb,e);
    std::vector<int> qi(nj*nb,0), qc(nj*nb,0);
    { lx_efx::RangeDec dec; dec.init(pl.data()+HEADER_BYTES,pl.size()-size_t(HEADER_BYTES)); Coder cd; cd.init(p);
      for(size_t j=0;j<nj;++j){
        int below=0;
        for(size_t b=fb;b<nb;++b){ const int d=get(dec,cd.iid[std::min(2,std::abs(below))])-cd.ai; qi[j*nb+b]=std::clamp((j?qi[(j-1)*nb+b]:0)+d,-p.iid_max,p.iid_max); below=d; }
        if(p.icc){ below=0;
            for(size_t b=fb;b<nb;++b){ const int d=get(dec,cd.icc[std::min(2,std::abs(below))])-cd.ac; qc[j*nb+b]=std::clamp((j?qc[(j-1)*nb+b]:0)+d,0,ICC_LEVELS-1); below=d; } }
      } }
    // fixed phase pattern of the decorrelator (deterministic)
    std::vector<std::complex<float>> ph(NBIN);
    { uint32_t s=0x2545F491u; for(int k=0;k<NBIN;++k){ s=s*1664525u+1013904223u; const double a=2.0*M_PI*double(s>>8)/16777216.0; ph[size_t(k)]=k<2? std::complex<float>(1.f,0.f) : std::complex<float>(float(std::cos(a)),float(std::sin(a))); } }
    const int D=p.delay;
    std::vector<std::vector<std::complex<float>>> hist(size_t(D+1),std::vector<std::complex<float>>(NBIN));
    std::vector<std::complex<float>> M(NBIN), dummy(NBIN), z(N);
    std::vector<float> outL(ns+size_t(N),0.f), outR(ns+size_t(N),0.f);
    std::vector<std::complex<float>> IL(NBIN), IR(NBIN);
    const auto& win=window(); const float inv=1.f/float(N);
    std::vector<float> ga(nb), gb(nb);
    for(size_t h=0;h<nh;++h){
        stft2(lr,2,ns,h,0,1,IL.data(),IR.data());
        for(int k=0;k<NBIN;++k) M[size_t(k)]=0.5f*(IL[size_t(k)]+IR[size_t(k)]);
        auto& cur=hist[h%size_t(D+1)]; cur=M;
        const auto& old=hist[(h+1)%size_t(D+1)];   // D hops earlier (zero at the start)
        const double u=double(h)/double(p.phop); const size_t j0=std::min(nj-1,size_t(u)), j1=std::min(nj-1,j0+1); const double f=u-double(j0);
        for(size_t b=0;b<nb;++b){
            const double iid=((1.0-f)*qi[j0*nb+b]+f*qi[j1*nb+b])*double(p.iid_step);
            const double rho=p.icc? (1.0-f)*icc_value(qc[j0*nb+b])+f*icc_value(qc[j1*nb+b]) : 1.0;
            const double r=std::pow(10.0,iid/20.0), c=r+1.0/r+2.0*rho, a=1.0+(r-1.0/r)/c;
            ga[b]=float(a); gb[b]=float(std::sqrt(std::max(0.0,4.0*r/c-a*a)));
        }
        for(int b=0;b<p.first;++b) for(int k=e[b];k<e[b+1];++k){   // hybrid: stereo from the core below the first PS band
            const std::complex<float> L=IL[size_t(k)], R=IR[size_t(k)];
            z[size_t(k)]=L+std::complex<float>(0.f,1.f)*R;
            if(k>0 && k<N/2) z[size_t(N-k)]=std::conj(L)+std::complex<float>(0.f,1.f)*std::conj(R);
        }
        for(int b=p.first;b<p.nb;++b){
            const float a=ga[size_t(b)], bb=gb[size_t(b)];
            float dsc=0.f;
            if(bb>0.f && h>=size_t(D)){ double em=0,ed=0; for(int k=e[b];k<e[b+1];++k){ em+=std::norm(M[size_t(k)]); ed+=std::norm(old[size_t(k)]); }
                dsc= ed>1e-30? float(std::min(1.0,std::sqrt(em/ed))) : 0.f; }
            for(int k=e[b];k<e[b+1];++k){
                const std::complex<float> m=M[size_t(k)], d=old[size_t(k)]*ph[size_t(k)]*(dsc*bb);
                const std::complex<float> L=a*m+d, R=(2.f-a)*m-d;
                // z = L + iR packs both real outputs into one inverse FFT
                z[size_t(k)]=L+std::complex<float>(0.f,1.f)*R;
                if(k>0 && k<N/2) z[size_t(N-k)]=std::conj(L)+std::complex<float>(0.f,1.f)*std::conj(R);
            }
        }
        fft().run(z.data(),true);
        const int64_t s0=int64_t(h)*H-H;
        for(int n=0;n<N;++n){ const int64_t t=s0+n; if(t<0 || t>=int64_t(ns)) continue; const float w=win[size_t(n)]*inv;
            outL[size_t(t)]+=z[size_t(n)].real()*w; outR[size_t(t)]+=z[size_t(n)].imag()*w; }
    }
    for(size_t t=0;t<ns;++t){ lr[2*t]=outL[t]; lr[2*t+1]=outR[t]; }
}

} // namespace lx_ps
