#pragma once
// LX-VOXEL low-rate extension "EFX" (energy fill / band gain correction), v1.
//
// Carried as a binary metadata entry (type 0x200) in the .vox trailer, so the
// core bitstream is unchanged and decoders without EFX still decode the core.
//
// Per frame, per channel (L,R), per group of `bands` ERB bands that are coded
// directly (delta>0 for every band of the group) one symbol idx in [-K,K],
// K=round(max/q), is transmitted. The decoder sets the group energy to
// E_dec*10^(idx*q/10): for idx>0 above `fillmin` Hz the missing energy goes into
// the quantisation holes as noise, otherwise the whole group is scaled.
// The symbol is coded with an adaptive frequency model (context: previous idx of
// the same group/channel, clipped to [-2,2]) and a carry-less range coder.
// Symbol presence and contexts depend on the holes (coefficients quantised to zero). Up to v0.55 the decoder
// found them as X==0 on the float spectrum; with FMA (AVX2 path) M/S bands leave rounding residues instead of
// exact zeros, so files moved between ISA paths desynchronised. v0.56 (flag `robust`, bit 7 of the version
// byte): holes come from the integer quantiser output and the fill frequency test is integer arithmetic, see
// lx_fill::State::process. Files without the flag decode exactly as before.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace lx_efx {

// tslots > 0 (version 3): temporal envelope of the noise fill. Per frame and channel that fills at least one group,
// `tslots` symbols give the energy of the fill in equal time slots of the block, in steps of `tq` dB around the mean.
// tns_lo < 48 (version 4): TNS side information is coded with the EFX symbols, see lx_fill::State::process.
// nmap > 0 (version 5): noise map. The fill range from fillmin to 20 kHz is split into nmap regions (equal on a log
// frequency scale). Per frame, channel and region that is filled, one adaptively coded bit: 0 = noise as before, 1 =
// structure: the holes take the spectrum one octave lower, shifted (not stretched), plus noise at nfloor/32 of its
// level; the level of every group stays the transmitted one. The encoder chooses per region on the original.
// nmode 2 instead: the region bit is the direction of the noise inside every group of the region (0 = louder towards
// the lower edge, 1 = towards the upper edge, +-ntilt/4 dB at the edges), and one bit per frame (both channels) chooses
// the kind of noise for all regions: 0 dense, 1 sparse (only about a quarter of the holes, the others silent).
struct Params { float q=2.0f, max=6.0f, fillmin=3000.f; int bands=3; int ver=2; int tslots=0; float tq=3.0f;
                int tns_lo=99, tns_order=4, tns_res=4, tns_nsplit=0; int tns_split[3]{}; int nmap=0, nfloor=8, nmode=1, ntilt=12;
                bool robust=false; };   // v0.56: ISA-independent holes (version byte | 0x80)
// Context of a symbol. Version 1: previous index of the same group/channel (5 contexts). Version 2: additionally the
// index of the group below in the same frame and the share of zero coefficients in the group (5*5*6 contexts); all
// three are integer decoder state.
constexpr int CTX_MAX=150;
inline int context(int ver,int prev_time,int prev_freq,int holes,int width){
    const int t=std::max(-2,std::min(2,prev_time))+2;
    if(ver<2) return t;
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
    // ANALYSE: original L/R MDCT per frame (captured by the encoder in coding order)
    std::vector<std::vector<float>> origL, origR; bool capture=false;
    // v0.51 (encoder): energy of the original above the coded range and of its mirror image below it, whole file
    int top100=0; double topHi[2]{}, topSrc[2]{};   // [0] half next to the coded edge, [1] outer half
    size_t pos=0;
    // v0.55 (encoder): ANALYSE without synthesis - the decoder stops after the EFX analysis of each frame
    // (no floor fill, TNS synthesis, mirror image or inverse transform); the PCM output then stays silent.
    bool spectra_only=false;
    RangeEnc enc; RangeDec dec; std::vector<uint8_t> payload;
    Model models[CTX_MAX]; int K=3;
    Model envm[10]; int KE=4;   // temporal envelope: +-KE steps, context = symbol of the previous slot (9 = first slot)
    Model tnsMode[4][3], tnsIdx[8];   // TNS: mode per region (context = mode of the previous frame), index per coefficient position
    Model nmapM[2][16][2];            // noise map: channel, region, bit of the same region in the previous frame
    Model nmapType[2];                // nmode 2: kind of noise per frame, context = previous frame
    uint64_t nmapBits[2]{}; uint64_t nmapTypeN[2]{};           // statistics: regions with noise / with structure
    uint64_t nsym=0;
    void reset_models(){ K=std::max(1,int(p.max/p.q+0.5f)); for(auto& m:models) m.init(2*K+1); for(auto& m:envm) m.init(2*KE+1);
        for(auto& r:tnsMode) for(auto& m:r) m.init(3); for(auto& m:tnsIdx) m.init(1<<std::max(2,std::min(6,p.tns_res)));
        for(auto& a:nmapM) for(auto& r:a) for(auto& m:r) m.init(2); for(auto& m:nmapType) m.init(2); nmapBits[0]=nmapBits[1]=0; nsym=0; pos=0; }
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

// payload: "EF" ver(1, | 0x80 = robust holes) q*4(u8) max(u8 dB) bands(u8) fillmin/10(u16 le) [ver >= 3: tslots(u8) tq*4(u8)]
//          [ver >= 4: tns_lo(u8) tns_order(u8) tns_res(u8) tns_nsplit(u8) tns_split[3](u8)] [ver 5: nmap(u8) nfloor(u8) nmode(u8) ntilt(u8)]
//          | range-coded symbols
inline std::vector<uint8_t> serialise(const Params& p,const std::vector<uint8_t>& rc){
    const int ver=p.nmap>0?5:(p.tns_lo<48?4:(p.tslots>0?3:p.ver));
    std::vector<uint8_t> o={'E','F',uint8_t(ver|(p.robust?0x80:0)),uint8_t(p.q*4.f+0.5f),uint8_t(p.max+0.5f),uint8_t(p.bands)};
    const uint16_t fm=uint16_t(p.fillmin/10.f+0.5f); o.push_back(uint8_t(fm&255)); o.push_back(uint8_t(fm>>8));
    if(ver>=3){ o.push_back(uint8_t(p.tslots)); o.push_back(uint8_t(p.tq*4.f+0.5f)); }
    if(ver>=4){ o.push_back(uint8_t(p.tns_lo)); o.push_back(uint8_t(p.tns_order)); o.push_back(uint8_t(p.tns_res)); o.push_back(uint8_t(p.tns_nsplit)); for(int i=0;i<3;++i) o.push_back(uint8_t(p.tns_split[i])); }
    if(ver>=5){ o.push_back(uint8_t(p.nmap)); o.push_back(uint8_t(p.nfloor)); o.push_back(uint8_t(p.nmode)); o.push_back(uint8_t(p.ntilt)); }
    o.insert(o.end(),rc.begin(),rc.end()); return o;
}
inline bool parse(const std::vector<uint8_t>& b,Params& p,size_t& off){
    if(b.size()<8||b[0]!='E'||b[1]!='F') return false;
    p.robust=(b[2]&0x80)!=0; p.ver=int(b[2]&0x7F);   // v0.56: bit 7 = robust holes; older decoders reject the trailer
    if(p.ver<1||p.ver>5) return false;                // and decode the core alone

    p.q=float(b[3])/4.f; p.max=float(b[4]); p.bands=std::max(1,int(b[5])); p.fillmin=float(uint16_t(b[6]|(b[7]<<8)))*10.f;
    if(!(p.q>0.f)||!(p.max>0.f)) return false;
    off=8; p.tslots=0;
    if(p.ver>=3){ if(b.size()<10) return false; p.tslots=int(b[8]); p.tq=float(b[9])/4.f; off=10; if(p.tslots<(p.ver>=4?0:1)||p.tslots>32||!(p.tq>0.f)) return false; }
    p.tns_lo=99;
    if(p.ver>=4){ if(b.size()<17) return false; p.tns_lo=int(b[10]); p.tns_order=int(b[11]); p.tns_res=int(b[12]); p.tns_nsplit=int(b[13]); for(int i=0;i<3;++i) p.tns_split[i]=int(b[14+i]); off=17;
        if(p.tns_order<1||p.tns_order>4||p.tns_res<2||p.tns_res>6||p.tns_nsplit<0||p.tns_nsplit>3) return false;
        for(int i=0;i<p.tns_nsplit;++i) if(p.tns_split[i]<=(i?p.tns_split[i-1]:p.tns_lo)||p.tns_split[i]>=48) return false; }
    p.nmap=0;
    if(p.ver>=5){ if(b.size()<21) return false; p.nmap=int(b[17]); p.nfloor=int(b[18]); p.nmode=int(b[19]); p.ntilt=int(b[20]); off=21;
        if(p.nmap<1||p.nmap>16||p.nmode<1||p.nmode>4) return false; }
    return true;
}
inline void begin_apply(const std::vector<uint8_t>& ext){
    Control& c=control(); c.mode=OFF; ++c.gen;
    Params p; size_t off=0; if(!parse(ext,p,off)) return;
    c.p=p; c.payload=ext; c.reset_models(); c.dec.init(c.payload.data()+off,c.payload.size()-off); c.mode=APPLY;
}
inline void begin_analyse(const Params& p){ Control& c=control(); c.p=p; c.reset_models(); c.enc=RangeEnc{}; c.mode=ANALYSE; ++c.gen; }
inline std::vector<uint8_t> end_analyse(){ Control& c=control(); c.mode=OFF; return serialise(c.p,c.enc.finish()); }

} // namespace lx_efx
