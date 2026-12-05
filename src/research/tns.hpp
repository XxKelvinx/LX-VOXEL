#pragma once
// RESEARCH: frequency-domain LPC (TNS) shared by both channels over the HF region.
// Side info is carried in an out-of-band file for falsification only; its exact
// fixed-length cost (1 + 4*P bits per active frame, 1 bit per inactive frame) is
// added to the measured size by the benchmark harness.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <array>
#include <vector>
namespace lx_tns {
constexpr int PMAX=8;
struct Params{ int8_t on=0; int8_t idx[PMAX]{}; };
// v0.47: one process-wide configuration instead of environment variables. The encoder fills it from the rate
// profile; the decoder takes lo / order / res / splits from the EFX header of the stream (decoder/fill_research.hpp).
// lo = first ERB band of the TNS range (>= 48: off); split[] = first bands of the further regions (at most 4 regions).
// v2: 1 = one filter for both channels, 2 = one per channel allowed. lagwin: lag window matched to the auditory time
// step. coef_bits / flag_bits: side-information cost assumed by the encoder's on/off decision (a filter is used when
// its prediction gain in bits exceeds it).
struct Config { int lo=99, order=4, res=4, v2=0, lagwin=0, crit=0, nsplit=0; int split[3]{}; double lagscale=1.0, coef_bits=4.0, flag_bits=1.0;
                // v0.50 guards of the encoder decision (no syntax): adeq > 0: no filter where a filter of order adeq_order
                // predicts more than (1+adeq) times the bits of the filter in use, i.e. the block holds several events and
                // the small filter cannot describe its envelope. nov > 0: no filter in frames whose novelty (loudest cell
                // pair against the preceding K_LONG samples, see the block decision) is below nov.
                // per > 0: no filter in frames whose envelope repeats within the block (lx_envelope_periodicity >= per):
                // a pulse train of a low tone has several pulses per block, a filter of order 2 describes one event.
                double adeq=0.0, nov=0.0, per=0.0, per2=0.0, per_nov=0.0; int adeq_order=8, per_reach=0; };   // per_nov > 0: the periodicity guard only holds while the frame novelty is below it   // per2: the novelty guard needs at least this periodicity
inline Config& config(){ static Config c; return c; }
inline int order(){ const int v=config().order; return v<1?1:(v>PMAX?PMAX:v); }
inline int lo_band(){ return config().lo; }
inline int split_band(){ static const int b=[](){const char*s=std::getenv("LX_TNS_SPLIT");return s?std::atoi(s):0;}(); return b; }
inline const char* side_path(){ return std::getenv("LX_TNS_SIDE"); }
inline int res(){ const int v=config().res; return v<2?2:(v>6?6:v); }
inline double IQf(){ return (double(1<<(res()-1))-0.5)/(3.14159265358979323846/2.0); }
inline double side_per_coef(){ return config().coef_bits; }
inline double side_flag(){ return config().flag_bits; }
inline double deq(int i){ return std::sin(double(i)/IQf()); }
inline void parcor_to_lpc(const double* k,int p,double* a){ // a[1..p], A(z)=1+sum a_j z^-j
    double t[PMAX+1]; for(int i=0;i<=p;++i) a[i]=0.0; a[0]=1.0;
    for(int m=1;m<=p;++m){ for(int j=0;j<=m;++j) t[j]=a[j]; for(int j=1;j<m;++j) a[j]=t[j]+k[m-1]*t[m-j]; a[m]=k[m-1]; }
}
// Analyse + filter in place. Returns params (on=0 => untouched).
inline Params analyse_filter(float* l,float* r,int lo,int hi){
    Params P; const int p=order(); const int n=hi-lo; if(n<=4*p) return P;
    double R[PMAX+1]{};
    for(int k=0;k<=p;++k){ double s=0.0; for(int i=lo+k;i<hi;++i) s+=double(l[i])*l[i-k]+double(r[i])*r[i-k]; R[k]=s; }
    if(!(R[0]>1e-24)) return P;
    // Levinson
    double a[PMAX+1]{1.0}, tmp[PMAX+1], k[PMAX]; double E=R[0];
    for(int m=1;m<=p;++m){ double acc=R[m]; for(int j=1;j<m;++j) acc+=a[j]*R[m-j]; const double km=-acc/E; k[m-1]=km;
        for(int j=0;j<=m;++j) tmp[j]=a[j]; for(int j=1;j<m;++j) a[j]=tmp[j]+km*tmp[m-j]; a[m]=km; E*=(1.0-km*km); if(!(E>0)) return P; }
    double kq[PMAX]; for(int m=0;m<p;++m){ const int lim=1<<(res()-1); int i=int(std::nearbyint(std::asin(std::fmax(-0.999999,std::fmin(0.999999,k[m])))*IQf())); i=i<-lim?-lim:(i>lim-1?lim-1:i); P.idx[m]=int8_t(i); kq[m]=deq(i); }
    double aq[PMAX+1]; parcor_to_lpc(kq,p,aq);
    // exact residual energy with quantized filter (zero history inside region)
    double Eres=0.0;
    for(int i=lo;i<hi;++i){ double yl=l[i],yr=r[i]; for(int j=1;j<=p && i-j>=lo;++j){ yl+=aq[j]*l[i-j]; yr+=aq[j]*r[i-j]; } Eres+=yl*yl+yr*yr; }
    const double gain_bits=0.5*double(2*n)*std::log2(R[0]/std::fmax(Eres,1e-300));
    const double side=side_flag()+side_per_coef()*double(p);
    if(!(gain_bits>side)) return Params{};
    P.on=1;
    std::vector<float> xl(l+lo,l+hi), xr(r+lo,r+hi);
    for(int i=0;i<n;++i){ double yl=xl[i],yr=xr[i]; for(int j=1;j<=p && i-j>=0;++j){ yl+=aq[j]*xl[i-j]; yr+=aq[j]*xr[i-j]; } l[lo+i]=float(yl); r[lo+i]=float(yr); }
    return P;
}
inline void synth(float* l,float* r,int lo,int hi,const Params& P){
    if(!P.on) return; const int p=order(); double kq[PMAX]; for(int m=0;m<p;++m) kq[m]=deq(P.idx[m]);
    double aq[PMAX+1]; parcor_to_lpc(kq,p,aq);
    for(int i=lo;i<hi;++i){ double xl=l[i],xr=r[i]; for(int j=1;j<=p && i-j>=lo;++j){ xl-=aq[j]*l[i-j]; xr-=aq[j]*r[i-j]; } l[i]=float(xl); r[i]=float(xr); }
}
inline void write_rec(size_t fi,const Params& P){
    const char* path=side_path(); if(!path) return;
    static FILE* f=nullptr; if(!f){ f=std::fopen(path,"wb+"); if(!f) return; }
    std::fseek(f,long(fi*sizeof(Params)),SEEK_SET); std::fwrite(&P,sizeof(Params),1,f); std::fflush(f);
}
inline Params read_rec(size_t fi){
    Params P{}; const char* path=side_path(); if(!path) return P;
    static FILE* f=nullptr; if(!f){ f=std::fopen(path,"rb"); if(!f) return P; }
    std::fseek(f,long(fi*sizeof(Params)),SEEK_SET); if(std::fread(&P,sizeof(Params),1,f)!=1) P=Params{}; return P;
}
}

namespace lx_tns {
// two-region wrapper: region A [lo,split) uses idx[0..p-1] and on bit0; region B [split,hi) idx[4..] bit1
inline Params analyse2(float* l,float* r,int lo,int split,int hi){
    if(split<=lo) return analyse_filter(l,r,lo,hi);
    Params A=analyse_filter(l,r,lo,split), B=analyse_filter(l,r,split,hi), P{};
    P.on=int8_t((A.on?1:0)|(B.on?2:0)); for(int m=0;m<4;++m){P.idx[m]=A.idx[m];P.idx[4+m]=B.idx[m];} return P;
}
inline void synth2(float* l,float* r,int lo,int split,int hi,const Params& P){
    if(split<=lo){ synth(l,r,lo,hi,P); return; }
    Params A{},B{}; A.on=int8_t(P.on&1); B.on=int8_t((P.on>>1)&1); for(int m=0;m<4;++m){A.idx[m]=P.idx[m];B.idx[m]=P.idx[4+m];}
    synth(l,r,lo,split,A); synth(l,r,split,hi,B);
}
}

namespace lx_tns {
inline std::vector<int> splits(){ return std::vector<int>(config().split,config().split+config().nsplit); }
// regions: [lo, s0), [s0, s1) ... [sN-1, hi). region r uses idx[r*PR..], PR = PMAX/nreg ; on bit r
template<class Edge> inline Params analyseN(float* l,float* r,const Edge& e,int lo_b,int hi){
    const auto sp=splits(); const int nreg=int(sp.size())+1; const int PR=PMAX/nreg; Params P{};
    int a=e[lo_b];
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi; const Params q=analyse_filter(l,r,a,b);
        if(q.on){ P.on=int8_t(P.on|(1<<g)); for(int m=0;m<PR;++m) P.idx[g*PR+m]=q.idx[m]; } a=b; }
    return P;
}
template<class Edge> inline void synthN(float* l,float* r,const Edge& e,int lo_b,int hi,const Params& P){
    const auto sp=splits(); const int nreg=int(sp.size())+1; const int PR=PMAX/nreg; int a=e[lo_b];
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi; Params q{}; q.on=int8_t((P.on>>g)&1); for(int m=0;m<PR;++m) q.idx[m]=P.idx[g*PR+m]; synth(l,r,a,b,q); a=b; }
}
}

namespace lx_tns {
inline void parcor_raw(const float* l,const float* r,int lo,int hi,int p,double* k){
    double R[PMAX+1]{}; for(int m=0;m<p;++m) k[m]=0.0;
    for(int kk=0;kk<=p;++kk){ double s=0.0; for(int i=lo+kk;i<hi;++i) s+=double(l[i])*l[i-kk]+double(r[i])*r[i-kk]; R[kk]=s; }
    if(!(R[0]>1e-24)) return; double a[PMAX+1]{1.0},t[PMAX+1]; double E=R[0];
    for(int m=1;m<=p;++m){ double acc=R[m]; for(int j=1;j<m;++j) acc+=a[j]*R[m-j]; const double km=-acc/E; k[m-1]=km; for(int j=0;j<=m;++j) t[j]=a[j]; for(int j=1;j<m;++j) a[j]=t[j]+km*t[m-j]; a[m]=km; E*=(1.0-km*km); if(!(E>0)) return; }
}
template<class Edge> inline void debug_dump(const float* l,const float* r,const Edge& e,int hi){
    static FILE* f=std::getenv("LX_TNS_DUMP")?std::fopen(std::getenv("LX_TNS_DUMP"),"w"):nullptr; if(!f) return;
    double a[PMAX],b[PMAX],c[PMAX],d[PMAX]; parcor_raw(l,r,e[24],e[32],2,a); parcor_raw(l,r,e[32],e[40],2,b); parcor_raw(l,r,e[40],hi,2,c); parcor_raw(l,r,e[16],e[24],2,d);
    std::fprintf(f,"%f %f %f %f %f %f %f %f\n",d[0],d[1],a[0],a[1],b[0],b[1],c[0],c[1]);
}
}

namespace lx_tns {
inline int perch(){ static const int v=[](){const char*s=std::getenv("LX_TNS_PERCH");return s?std::atoi(s):0;}(); return v; }
inline int maxblock_only(){ static const int v=[](){const char*s=std::getenv("LX_TNS_LONGONLY");return s?std::atoi(s):0;}(); return v; }
// per-channel: region g, channel c -> idx[(c*nreg+g)*PR2], on bit (c*4+g)
template<class Edge> inline Params analyseNc(float* l,float* r,const Edge& e,int lo_b,int hi){
    if(!perch()) return analyseN(l,r,e,lo_b,hi);
    const auto sp=splits(); const int nreg=int(sp.size())+1; const int PR2=PMAX/(2*nreg); Params P{};
    std::vector<float> zero(size_t(hi),0.0f);
    int a=e[lo_b];
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi;
        for(int c=0;c<2;++c){ float* x=c?r:l; const Params q=analyse_filter(x,zero.data(),a,b);
            if(q.on){ P.on=int8_t(P.on|(1<<(c*4+g))); for(int m=0;m<PR2;++m) P.idx[(c*nreg+g)*PR2+m]=q.idx[m]; } }
        a=b; }
    return P;
}
template<class Edge> inline void synthNc(float* l,float* r,const Edge& e,int lo_b,int hi,const Params& P){
    if(!perch()){ synthN(l,r,e,lo_b,hi,P); return; }
    const auto sp=splits(); const int nreg=int(sp.size())+1; const int PR2=PMAX/(2*nreg); int a=e[lo_b];
    std::vector<float> zero(size_t(hi),0.0f);
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi;
        for(int c=0;c<2;++c){ Params q{}; q.on=int8_t((P.on>>(c*4+g))&1); for(int m=0;m<PR2;++m) q.idx[m]=P.idx[(c*nreg+g)*PR2+m]; synth(c?r:l,zero.data(),a,b,q); std::fill(zero.begin(),zero.end(),0.0f); }
        a=b; }
}
}
namespace lx_tns {
// ---- v2: per-region RD mode {off, shared, per-channel}; record layout fixed 17 bytes ----
struct P2 { uint8_t mode[4]{}; int8_t idx[4][2][4]{}; };  // mode: 0 off,1 shared,2 perch ; idx[g][c][m]
// v0.47: parameters of all frames of the encode in progress (encoder, same order as the captured EFX originals)
// and those of the frame being decoded (set by lx_fill::State::process, read by the decoder before synthesis).
inline std::vector<P2>& captured(){ static std::vector<P2> v; return v; }
inline P2& current(){ static P2 p; return p; }
inline int v2(){ return config().v2; }
inline int ordA(){ return 0; }
inline int lagwin(){ return config().lagwin; }
inline double lagscale(){ return config().lagscale; }
inline int& blockK(){ static thread_local int k=1024; return k; }
inline int crit(){ return config().crit; }
inline float& frame_novelty(){ static thread_local float v=1.0e9f; return v; }   // set by the encoder before analyse_v2
inline float& frame_periodicity(){ static thread_local float v=0.0f; return v; }  // likewise
// prediction gain in bits of an unquantised filter of order p (same lag window as fit)
inline double raw_gain_bits(const float* l,const float* r,int lo,int hi,int p){
    const int n=hi-lo; if(n<=4*p) return 0.0;
    double R[PMAX+1]{};
    for(int k=0;k<=p;++k){ double s=0.0; for(int i=lo+k;i<hi;++i) s+=double(l[i])*l[i-k]+(r?double(r[i])*r[i-k]:0.0); R[k]=s; }
    if(!(R[0]>1e-24)) return 0.0;
    if(config().lagwin){ const double K=double(blockK()), st=564.0/std::sqrt(12.0); for(int k=1;k<=p;++k){ const double w=2.0*3.14159265358979323846*st*double(k)/(2.0*K); R[k]*=std::exp(-0.5*w*w*config().lagscale); } }
    double a[PMAX+1]{1.0},t[PMAX+1]; double E=R[0];
    for(int m=1;m<=p;++m){ double acc=R[m]; for(int j=1;j<m;++j) acc+=a[j]*R[m-j]; const double km=-acc/E; for(int j=0;j<=m;++j) t[j]=a[j]; for(int j=1;j<m;++j) a[j]=t[j]+km*t[m-j]; a[m]=km; E*=(1.0-km*km); if(!(E>0)) break; }
    return 0.5*double(n)*(r?2.0:1.0)*std::log2(R[0]/std::fmax(E,1e-300));
}
struct Fit { int8_t idx[4]{}; double gain_bits=0.0; double aq[PMAX+1]{}; bool ok=false; };
inline Fit fit(const float* l,const float* r,int lo,int hi,int p){   // r may be nullptr
    Fit F; const int n=hi-lo; if(n<=4*p) return F;
    double R[PMAX+1]{};
    if(r){ for(int k=0;k<=p;++k){ double s=0.0; for(int i=lo+k;i<hi;++i) s+=double(l[i])*l[i-k]+double(r[i])*r[i-k]; R[k]=s; } }
    else { for(int k=0;k<=p;++k){ double s=0.0; for(int i=lo+k;i<hi;++i) s+=double(l[i])*l[i-k]+0.0; R[k]=s; } }
    if(!(R[0]>1e-24)) return F;
    // Gaussian lag window = temporal smoothing of the squared Hilbert envelope with a Gaussian whose
    // standard deviation equals the auditory analysis step (564 samples @48k, Zimtohrli 85 Hz frame).
    // Lag k across n frequency bins of a K-bin frame corresponds to temporal frequency k/(2K) cycles/sample.
    if(lagwin()){ const double K=double(blockK()), st=564.0/std::sqrt(12.0); /* variance-matched box of one auditory step */ for(int k=1;k<=p;++k){ const double w=2.0*3.14159265358979323846*st*double(k)/(2.0*K); R[k]*=std::exp(-0.5*w*w*lagscale()); } }
    double a[PMAX+1]{1.0},t[PMAX+1],k[PMAX]; double E=R[0];
    for(int m=1;m<=p;++m){ double acc=R[m]; for(int j=1;j<m;++j) acc+=a[j]*R[m-j]; const double km=-acc/E; k[m-1]=km; for(int j=0;j<=m;++j) t[j]=a[j]; for(int j=1;j<m;++j) a[j]=t[j]+km*t[m-j]; a[m]=km; E*=(1.0-km*km); if(!(E>0)) return F; }
    double kq[PMAX]; const int lim=1<<(res()-1);
    for(int m=0;m<p;++m){ int i=int(std::nearbyint(std::asin(std::fmax(-0.999999,std::fmin(0.999999,k[m])))*IQf())); i=i<-lim?-lim:(i>lim-1?lim-1:i); F.idx[m]=int8_t(i); kq[m]=deq(i); }
    parcor_to_lpc(kq,p,F.aq);
    double Er=0.0;
    {   // same arithmetic as the plain loop (j ascending, yl*yl+yr*yr), with the edge and channel tests hoisted
        const int e=std::min(hi,lo+p); const double* aq=F.aq;
        if(r){
            for(int i=lo;i<e;++i){ double yl=l[i],yr=r[i]; for(int j=1;j<=i-lo;++j){ yl+=aq[j]*l[i-j]; yr+=aq[j]*r[i-j]; } Er+=yl*yl+yr*yr; }
            for(int i=e;i<hi;++i){ double yl=l[i],yr=r[i]; for(int j=1;j<=p;++j){ yl+=aq[j]*l[i-j]; yr+=aq[j]*r[i-j]; } Er+=yl*yl+yr*yr; }
        } else {
            for(int i=lo;i<e;++i){ double yl=l[i]; for(int j=1;j<=i-lo;++j) yl+=aq[j]*l[i-j]; Er+=yl*yl+0.0*0.0; }
            for(int i=e;i<hi;++i){ double yl=l[i]; for(int j=1;j<=p;++j) yl+=aq[j]*l[i-j]; Er+=yl*yl+0.0*0.0; }
        }
    }
    const double nc=double(n)*(r?2.0:1.0);
    // crit 0: coding gain AM/GM (= R0/Er).  crit 1: relative-error (log-spectral) gain AM/HM of the
    // AR temporal envelope sigma^2/|A|^2:  mean(1/|A|^2)*mean(|A|^2) = (R0/Er)*sum_j aq_j^2  (closed form).
    double sa=0.0; for(int j=0;j<=p;++j) sa+=F.aq[j]*F.aq[j];
    const double G=(R[0]/std::fmax(Er,1e-300))*(crit()?sa:1.0);
    F.gain_bits=0.5*nc*std::log2(G); F.ok=true; return F;
}
inline void apply_fir(float* x,int lo,int hi,const double* aq,int p){
    std::vector<float> s(x+lo,x+hi); const int n=hi-lo;
    for(int i=0;i<n;++i){ double y=s[i]; for(int j=1;j<=p && i-j>=0;++j) y+=aq[j]*s[i-j]; x[lo+i]=float(y); }
}
inline void apply_iir(float* x,int lo,int hi,const double* aq,int p){
    for(int i=lo;i<hi;++i){ double y=x[i]; for(int j=1;j<=p && i-j>=lo;++j) y-=aq[j]*x[i-j]; x[i]=float(y); }
}
inline void lpc_from_idx(const int8_t* idx,int p,double* aq){ double kq[PMAX]; for(int m=0;m<p;++m) kq[m]=deq(idx[m]); parcor_to_lpc(kq,p,aq); }
// side-bit estimates for the RD decision (entropy-coded cost per parcor index and per mode symbol)
template<class Edge> inline P2 analyse_v2(float* l,float* r,const Edge& e,int lo_b,int hi,int p){
    const auto sp=splits(); const int nreg=int(sp.size())+1; P2 P{};
    const double cb=side_per_coef(), mb=side_flag();
    int a=e[lo_b];
    const bool stale=(config().nov>0.0 && double(frame_novelty())<config().nov && double(frame_periodicity())>=config().per2) || (config().per>0.0 && double(frame_periodicity())>=config().per && (config().per_nov<=0.0 || double(frame_novelty())<config().per_nov));
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi;
        if(stale){ a=b; continue; }
        if(config().adeq>0.0){ const int ph=std::min(PMAX,std::max(p+1,config().adeq_order));
            if(raw_gain_bits(l,r,a,b,ph)>(1.0+config().adeq)*std::fmax(raw_gain_bits(l,r,a,b,p),1.0)){ a=b; continue; } }
        const Fit S=fit(l,r,a,b,p), L=fit(l,nullptr,a,b,p), R=fit(r,nullptr,a,b,p);
        const double js=S.ok?S.gain_bits-(mb+cb*p):0.0;
        const double jc=(L.ok&&R.ok&&v2()>=2)?L.gain_bits+R.gain_bits-(mb+1.0+2.0*cb*p):0.0;
        const bool prefer_c=(v2()>=3);
        if(js>0.0 && (prefer_c ? !(jc>0.0) : js>=jc)){ P.mode[g]=1; for(int m=0;m<p;++m) P.idx[g][0][m]=S.idx[m]; apply_fir(l,a,b,S.aq,p); apply_fir(r,a,b,S.aq,p); }
        else if(jc>0.0){ P.mode[g]=2; for(int m=0;m<p;++m){P.idx[g][0][m]=L.idx[m];P.idx[g][1][m]=R.idx[m];} apply_fir(l,a,b,L.aq,p); apply_fir(r,a,b,R.aq,p); }
        a=b; }
    for(int g=0;g<4;++g) P.mode[g]=uint8_t(P.mode[g]|(p<<4));
    return P;
}
template<class Edge> inline void synth_v2(float* l,float* r,const Edge& e,int lo_b,int hi,const P2& P,int p){
    const auto sp=splits(); const int nreg=int(sp.size())+1; int a=e[lo_b];
    for(int g=0;g<nreg;++g){ const int b=(g<nreg-1)?e[sp[g]]:hi; double aq[PMAX+1];
        if((P.mode[g]&15)==1){ lpc_from_idx(P.idx[g][0],p,aq); apply_iir(l,a,b,aq,p); apply_iir(r,a,b,aq,p); }
        else if((P.mode[g]&15)==2){ lpc_from_idx(P.idx[g][0],p,aq); apply_iir(l,a,b,aq,p); lpc_from_idx(P.idx[g][1],p,aq); apply_iir(r,a,b,aq,p); }
        a=b; }
}
inline void write2(size_t fi,const P2& P){ const char* path=side_path(); if(!path) return; static FILE* f=nullptr; if(!f){f=std::fopen(path,"wb+"); if(!f) return;} std::fseek(f,long(fi*sizeof(P2)),SEEK_SET); std::fwrite(&P,sizeof(P2),1,f); std::fflush(f); }
inline P2 read2(size_t fi){ P2 P{}; const char* path=side_path(); if(!path) return P; static FILE* f=nullptr; if(!f){f=std::fopen(path,"rb"); if(!f) return P;} std::fseek(f,long(fi*sizeof(P2)),SEEK_SET); if(std::fread(&P,sizeof(P2),1,f)!=1) P=P2{}; return P; }
inline int order_for(int k){ return (ordA()>0 && k<1024)?ordA():order(); }
}
