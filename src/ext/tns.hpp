#pragma once
// TNS (v0.47): frequency-domain LPC over the high ERB bands, one filter per region shared by both channels or one
// per channel. The parameters travel in the INF trailer (ext/inf.hpp); the encoder fills the configuration from
// the rate profile, the decoder from the INF header.
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <array>
#include <vector>
namespace lx_tns {
constexpr int PMAX=8;
// v0.47: one process-wide configuration instead of environment variables. The encoder fills it from the rate
// profile; the decoder takes lo / order / res / splits from the INF header of the stream (decoder/inf_fill.hpp).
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
inline int res(){ const int v=config().res; return v<2?2:(v>6?6:v); }
inline double IQf(){ return (double(1<<(res()-1))-0.5)/(3.14159265358979323846/2.0); }
inline double side_per_coef(){ return config().coef_bits; }
inline double side_flag(){ return config().flag_bits; }
inline double deq(int i){ return std::sin(double(i)/IQf()); }
inline void parcor_to_lpc(const double* k,int p,double* a){ // a[1..p], A(z)=1+sum a_j z^-j
    double t[PMAX+1]; for(int i=0;i<=p;++i) a[i]=0.0; a[0]=1.0;
    for(int m=1;m<=p;++m){ for(int j=0;j<=m;++j) t[j]=a[j]; for(int j=1;j<m;++j) a[j]=t[j]+k[m-1]*t[m-j]; a[m]=k[m-1]; }
}
inline std::vector<int> splits(){ return std::vector<int>(config().split,config().split+config().nsplit); }
}

namespace lx_tns {
// ---- v2: per-region RD mode {off, shared, per-channel}; record layout fixed 17 bytes ----
struct P2 { uint8_t mode[4]{}; int8_t idx[4][2][4]{}; };  // mode: 0 off,1 shared,2 perch ; idx[g][c][m]
// v0.47: parameters of all frames of the encode in progress (encoder, same order as the captured INF originals)
// and those of the frame being decoded (set by lx_fill::State::process, read by the decoder before synthesis).
inline std::vector<P2>& captured(){ static std::vector<P2> v; return v; }
inline P2& current(){ static P2 p; return p; }
inline int v2(){ return config().v2; }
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
inline int order_for(int){ return order(); }
}
