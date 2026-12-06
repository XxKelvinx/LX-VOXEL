#pragma once
// LX-VOXEL extension INF (Intelligent Noise Fill): the noise fill with its level, temporal envelope and stereo
// position, together with BEC (Band Energy Correction) and the TNS side information.
// One index per group carries the energy the group should have. Where the index asks for more energy and the group
// lies above `fillmin`, INF puts the missing energy into the quantisation holes as noise. Everywhere else BEC scales
// the coded coefficients of the group to that energy.
//
// Carried as a binary metadata entry (type 0x200) in the .voxel trailer. The v0.57 encoder writes it into every file.
//
// Per frame, per channel (L,R; only L for a mono core), per group of `bands` ERB bands that are coded directly
// (delta>0 for every band of the group) one symbol idx in [-K,K], K=round(max/q), is transmitted. The decoder sets
// the group energy to E_dec*10^(idx*q/10): for idx>0 above `fillmin` Hz the missing energy goes into the
// quantisation holes as noise (INF), otherwise the whole group is scaled (BEC). The symbol is coded with an adaptive frequency
// model and a carry-less range coder; its context is the previous index of the same group/channel, the index of the
// group below in the same frame and the share of holes in the group (5*5*6 contexts, all integer decoder state).
// Holes are the coefficients whose integer is zero (decoder integer state, identical on every ISA path; flag bit 7
// of the version byte, set since v0.56 and required).
// Version 4 adds the temporal envelope of the noise fill (`tslots` symbols per frame and channel that fills at least
// one group, steps of `tq` dB around the mean) and the TNS side information of every frame (tns_lo < 48), see
// lx_fill::State::process (decoder/inf_fill.hpp).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace lx_inf {

struct Params { float q=2.0f, max=6.0f, fillmin=3000.f; int bands=3; int tslots=0; float tq=3.0f;
                int tns_lo=99, tns_order=4, tns_res=4, tns_nsplit=0; int tns_split[3]{}; };
constexpr int CTX_MAX=150;
inline int context(int prev_time,int prev_freq,int holes,int width){
    const int t=std::max(-2,std::min(2,prev_time))+2;
    const int f=std::max(-2,std::min(2,prev_freq))+2;
    const int z= holes<=0?0 : holes>=width?5 : 1+std::min(3,(4*holes)/width);
    return t+5*(f+5*z);
}

class RangeEnc {
public:
    void encode(uint32_t cum,uint32_t freq,uint32_t tot){
        range_/=tot; low_+=cum*range_; range_*=freq;
        normalise();
    }
    std::vector<uint8_t> finish(){ for(int i=0;i<4;++i){ out_.push_back(uint8_t(low_>>24)); low_<<=8; } return std::move(out_); }
private:
    static constexpr uint32_t TOP=1u<<24, BOT=1u<<16;
    void normalise(){
        while((low_^(low_+range_))<TOP || (range_<BOT && ((range_=(0u-low_)&(BOT-1u)),true))){ out_.push_back(uint8_t(low_>>24)); low_<<=8; range_<<=8; }
    }
    uint32_t low_=0, range_=0xFFFFFFFFu; std::vector<uint8_t> out_;
};

class RangeDec {
public:
    void init(const uint8_t* p,size_t n){ p_=p; e_=p+n; low_=0; range_=0xFFFFFFFFu; code_=0; for(int i=0;i<4;++i) code_=(code_<<8)|next(); }
    uint32_t get_freq(uint32_t tot){ range_/=tot; const uint32_t v=(code_-low_)/range_; return v<tot?v:tot-1u; }
    void decode(uint32_t cum,uint32_t freq){
        low_+=cum*range_; range_*=freq;
        while((low_^(low_+range_))<TOP || (range_<BOT && ((range_=(0u-low_)&(BOT-1u)),true))){ code_=(code_<<8)|next(); low_<<=8; range_<<=8; }
    }
private:
    static constexpr uint32_t TOP=1u<<24, BOT=1u<<16;
    uint32_t next(){ return p_<e_? *p_++ : 0u; }
    const uint8_t* p_=nullptr; const uint8_t* e_=nullptr; uint32_t low_=0, range_=0, code_=0;
};

// adaptive frequency model, increment 2 over an initial count of 1 per symbol
struct Model {
    std::vector<uint16_t> f; uint32_t tot=0;
    void init(int n){ f.assign(size_t(n),1); tot=uint32_t(n); }
    void update(int s){ f[size_t(s)]+=2; tot+=2; if(tot>(1u<<15)){ tot=0; for(auto& v:f){ v=uint16_t((v+1)/2); tot+=v; } } }
    uint32_t cum(int s) const { uint32_t c=0; for(int i=0;i<s;++i) c+=f[size_t(i)]; return c; }
};

enum Mode : int { OFF=0, ANALYSE=1, APPLY=2 };

struct Control {
    int mode=OFF; Params p; uint32_t gen=0;
    // v0.64.3 (encoder): the quantised coordinates of every frame, handed from the quant loop straight to the analysis
    // decode, which then does not entropy-decode the coefficient stream a second time (the values are the same by
    // construction; --verify still decodes the finished file from its bytes). One entry per frame, sized before the
    // quant loop starts; the quant loop fills frame fi before the superframe that holds it is emitted, the analysis
    // decode reads it after it has received that superframe. Trailing zeros are not stored.
    struct QFrame { std::vector<int16_t> d; int nA=-1, nB=0; bool wide=false;
        void set(const int32_t* a,const int32_t* b,int k){
            int na=k, nb=k; while(na>0 && a[na-1]==0) --na; while(nb>0 && b[nb-1]==0) --nb;
            bool w=false; for(int i=0;i<na;++i) w|=(a[i]<-32768 || a[i]>32767); for(int i=0;i<nb;++i) w|=(b[i]<-32768 || b[i]>32767);
            d.resize(size_t(na+nb)*(w?2u:1u)); int16_t* o=d.data();
            const auto put=[&](const int32_t* q,int n){ for(int i=0;i<n;++i){ const uint32_t u=uint32_t(q[i]); *o++=int16_t(uint16_t(u)); if(w) *o++=int16_t(uint16_t(u>>16)); } };
            put(a,na); put(b,nb); wide=w; nB=nb; nA=na; }
        void get(int32_t* a,int32_t* b,int k) const {
            const int16_t* s=d.data();
            const auto take=[&](int32_t* q,int n){ for(int i=0;i<n;++i){ if(wide){ const uint32_t lo=uint16_t(s[0]), hi=uint16_t(s[1]); s+=2; q[i]=int32_t(lo|(hi<<16)); } else q[i]=*s++; } for(int i=n;i<k;++i) q[i]=0; };
            take(a,std::min(nA,k)); if(nA>k) s+=size_t(nA-k)*(wide?2u:1u); take(b,std::min(nB,k)); }
    };
    std::vector<QFrame> qfeed; bool qfeed_on=false;
    // ANALYSE: original L/R MDCT per frame (captured by the encoder in coding order)
    std::vector<std::vector<float>> origL, origR; bool capture=false;
    // v0.51 (encoder): energy of the original above the coded range and of its mirror image below it, whole file
    int top100=0; double topHi[2]{}, topSrc[2]{};   // [0] half next to the coded edge, [1] outer half
    size_t pos=0;
    // v0.55 (encoder): ANALYSE without synthesis - the decoder stops after the INF analysis of each frame
    // (no floor fill, TNS synthesis, mirror image or inverse transform); the PCM output then stays silent.
    bool spectra_only=false;
    RangeEnc enc; RangeDec dec; std::vector<uint8_t> payload;
    Model models[CTX_MAX]; int K=3;
    Model envm[10]; int KE=4;   // temporal envelope: +-KE steps, context = symbol of the previous slot (9 = first slot)
    Model tnsMode[4][3], tnsIdx[8];   // TNS: mode per region (context = mode of the previous frame), index per coefficient position
    uint64_t nsym=0;
    void reset_models(){ K=std::max(1,int(p.max/p.q+0.5f)); for(auto& m:models) m.init(2*K+1); for(auto& m:envm) m.init(2*KE+1);
        for(auto& r:tnsMode) for(auto& m:r) m.init(3); for(auto& m:tnsIdx) m.init(1<<std::max(2,std::min(6,p.tns_res)));
        nsym=0; pos=0; }
    void put_sym(Model& m,int s){ enc.encode(m.cum(s),m.f[size_t(s)],m.tot); m.update(s); ++nsym; }
    int get_sym(Model& m){ const int n=int(m.f.size()); const uint32_t v=dec.get_freq(m.tot); uint32_t c=0; int s=0; for(;s<n-1;++s){ if(c+m.f[size_t(s)]>v) break; c+=m.f[size_t(s)]; } dec.decode(c,m.f[size_t(s)]); m.update(s); ++nsym; return s; }
    void put_env(int ctx,int v){ Model& m=envm[ctx]; const int s=v+KE; enc.encode(m.cum(s),m.f[size_t(s)],m.tot); m.update(s); ++nsym; }
    int get_env(int ctx){ Model& m=envm[ctx]; const uint32_t v=dec.get_freq(m.tot); uint32_t c=0; int s=0; for(;s<2*KE;++s){ if(c+m.f[size_t(s)]>v) break; c+=m.f[size_t(s)]; } dec.decode(c,m.f[size_t(s)]); m.update(s); ++nsym; return s-KE; }
    void put(int ctx,int idx){ Model& m=models[ctx]; const int s=idx+K; enc.encode(m.cum(s),m.f[size_t(s)],m.tot); m.update(s); ++nsym; }
    int get(int ctx){ Model& m=models[ctx]; const uint32_t v=dec.get_freq(m.tot); uint32_t c=0; int s=0; for(;s<2*K;++s){ if(c+m.f[size_t(s)]>v) break; c+=m.f[size_t(s)]; } dec.decode(c,m.f[size_t(s)]); m.update(s); ++nsym; return s-K; }
};
Control& control();   // single instance, defined in decoder/dispatch.cpp

// v0.51 blind extension above the coded range: the decoder mirrors the top of the coded range upwards to top100*100 Hz
// and attenuates it linearly in dB from att0*0.5 dB at the coded edge to att1*0.5 dB at the upper end. The encoder
// measures on the original, for the inner and the outer half of that width, how much quieter the band is than its
// mirror image below the edge, and lays the ramp through both values.
inline int top_bin(int k,int top100){ return std::min(k,(k*top100)/240); }
inline bool top_ramp_for(const double* e_hi,const double* e_src,int& att0,int& att1){   // false: nothing up there
    if(!(e_src[0]>1.0e-20) || !(e_src[1]>1.0e-20)) return false;
    const double r0=-10.0*std::log10((e_hi[0]+1.0e-30)/e_src[0]), r1=-10.0*std::log10((e_hi[1]+1.0e-30)/e_src[1]);   // attenuation at 1/4 and 3/4
    if(r0>30.0) return false;
    const double d=std::max(0.0,2.0*(r1-r0)), a0=std::max(0.0,r0-0.25*d), a1=a0+d;
    att0=std::min(255,int(2.0*a0+0.5)); att1=std::min(255,std::max(att0,int(2.0*a1+0.5)));
    return true;
}

// payload: "EF" ver|0x80 (u8) q*4(u8) max(u8 dB) bands(u8) fillmin/10(u16 le)
//          [ver 4: tslots(u8) tq*4(u8) tns_lo(u8) tns_order(u8) tns_res(u8) tns_nsplit(u8) tns_split[3](u8)]
//          | range-coded symbols
// Version 2 (no TNS, no temporal envelope) or 4; bit 7 (holes from the integers, v0.56) is always set.
inline std::vector<uint8_t> serialise(const Params& p,const std::vector<uint8_t>& rc){
    const int ver=(p.tns_lo<48 || p.tslots>0)?4:2;   // v0.63: version 4 also carries the time slots alone (tns_lo >= 48 = no TNS)
    std::vector<uint8_t> o={'E','F',uint8_t(ver|0x80),uint8_t(p.q*4.f+0.5f),uint8_t(p.max+0.5f),uint8_t(p.bands)};
    const uint16_t fm=uint16_t(p.fillmin/10.f+0.5f); o.push_back(uint8_t(fm&255)); o.push_back(uint8_t(fm>>8));
    if(ver==4){ o.push_back(uint8_t(p.tslots)); o.push_back(uint8_t(p.tq*4.f+0.5f));
                o.push_back(uint8_t(p.tns_lo)); o.push_back(uint8_t(p.tns_order)); o.push_back(uint8_t(p.tns_res)); o.push_back(uint8_t(p.tns_nsplit)); for(int i=0;i<3;++i) o.push_back(uint8_t(p.tns_split[i])); }
    o.insert(o.end(),rc.begin(),rc.end()); return o;
}
inline bool parse(const std::vector<uint8_t>& b,Params& p,size_t& off){
    if(b.size()<8||b[0]!='E'||b[1]!='F') return false;
    if(b[2]!=(2|0x80) && b[2]!=(4|0x80)) return false;   // older trailers (versions 1, 3, 5, holes from the float spectrum)
    const int ver=int(b[2]&0x7F);
    p.q=float(b[3])/4.f; p.max=float(b[4]); p.bands=std::max(1,int(b[5])); p.fillmin=float(uint16_t(b[6]|(b[7]<<8)))*10.f;
    if(!(p.q>0.f)||!(p.max>0.f)) return false;
    off=8; p.tslots=0; p.tns_lo=99;
    if(ver==4){ if(b.size()<17) return false; p.tslots=int(b[8]); p.tq=float(b[9])/4.f; if(p.tslots>32||!(p.tq>0.f)) return false;
        p.tns_lo=int(b[10]); p.tns_order=int(b[11]); p.tns_res=int(b[12]); p.tns_nsplit=int(b[13]); for(int i=0;i<3;++i) p.tns_split[i]=int(b[14+i]); off=17;
        if(p.tns_order<1||p.tns_order>4||p.tns_res<2||p.tns_res>6||p.tns_nsplit<0||p.tns_nsplit>3) return false;
        for(int i=0;i<p.tns_nsplit;++i) if(p.tns_split[i]<=(i?p.tns_split[i-1]:p.tns_lo)||p.tns_split[i]>=48) return false; }
    return true;
}
inline void begin_apply(const std::vector<uint8_t>& ext){
    Control& c=control(); c.mode=OFF; ++c.gen;
    Params p; size_t off=0; if(!parse(ext,p,off)) throw std::runtime_error("unsupported VOX stream: INF trailer of an encoder older than LX-VOXEL v0.56 or of an unknown one");
    c.p=p; c.payload=ext; c.reset_models(); c.dec.init(c.payload.data()+off,c.payload.size()-off); c.mode=APPLY;
}
inline void begin_analyse(const Params& p){ Control& c=control(); c.p=p; c.reset_models(); c.enc=RangeEnc{}; c.mode=ANALYSE; ++c.gen; }
inline std::vector<uint8_t> end_analyse(){ Control& c=control(); c.mode=OFF; return serialise(c.p,c.enc.finish()); }

} // namespace lx_inf
