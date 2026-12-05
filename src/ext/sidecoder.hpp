#pragma once
// LX-VOXEL adaptive side-information coder (header flag 0x0200, "adaptive side information").
//
// With the flag set, everything that the older syntax wrote raw or with fixed Rice codes -- the control byte and the
// block-size / overlap planes of every frame, the intensity-stereo angles, the SGC flags and angles, the SFC mask,
// gains, modes, AR(2), tilt and IFC fields, the anti-collapse ("AC") gains of the top bands and the sizes of the other
// streams of the superframe -- goes through one adaptive binary range coder. One stream per superframe:
//
//     sizes                 scale-rANS bytes, LR-rANS bytes (not with flag 0x0400), then per raw escape stream
//                           (scale, LR, magnitude) a presence bit and its size
//     frame 0 .. n-1        code_frame(): control fields, SGC, intensity angles, SFC
//     with flag 0x0400      the step codes of all frames (code_step(), 48 per frame), then the L/R step ratios of the
//                           L/R frames (code_lr()); the two rANS streams are then empty
//     AC gains              code_ac(), in decoding order (frame, band); the decoder reads them while it decodes the
//                           coefficients, after all frames of the superframe have been parsed
//
// The coder is the LZMA binary range coder (32-bit range, carry propagation through a cache byte). Probabilities are
// 16-bit with a count-based adaptation rate 1/(n+1.5) that settles at 1/(LIMIT+1.5); 12 bits enter the coder.
// Integer arithmetic only. Models, predictors and context history persist over the whole file (the decoder has no
// random access: its coefficient models persist the same way). Encoder and decoder run the same template functions,
// with Enc or Dec as the coder, so the two cannot drift apart.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace lx_side {

constexpr int NG=20;      // SGC groups (pairs of the bands below the SFC range)
constexpr int NB=8;       // top bands: SFC / AC / intensity stereo
constexpr int NSTEP=48;   // bands with a step code
constexpr int NLR=16;     // L/R ratio groups of a frame, at most
constexpr int LIMIT=60;   // adaptation settles at 1/(LIMIT+1.5); measured 16 / 30 / 60: 60 smallest, by 0.3 % against 30
constexpr int LIMIT_MAX=62;

struct Prob { uint16_t p=32768; uint8_t n=0; };   // p = P(bit == 0) in 1/65536

struct RecipTable { std::array<uint16_t,LIMIT_MAX+1> r{}; constexpr RecipTable(){ for(int n=0;n<=LIMIT_MAX;++n) r[size_t(n)]=uint16_t((2u*65536u)/uint32_t(2*n+3)); } };
inline constexpr RecipTable RECIP{};

inline void adapt(Prob& s,int bit,int limit){
    const uint32_t r=RECIP.r[s.n];
    if(bit) s.p=uint16_t(uint32_t(s.p)-((uint32_t(s.p)*r)>>16));
    else    s.p=uint16_t(uint32_t(s.p)+(((65536u-uint32_t(s.p))*r)>>16));
    if(int(s.n)<limit) ++s.n;
}
inline uint32_t prob12(const Prob& s){ const uint32_t q=uint32_t(s.p)>>4; return q<1u?1u:(q>4095u?4095u:q); }

// Cost statistics of the encoder (research only; never touches the stream).
enum Cat : int { CAT_SIZE=0, CAT_CTRL, CAT_SGC, CAT_IS, CAT_SFC, CAT_AC, CAT_STEP, CAT_LR, CAT_N };
struct Stats { std::array<double,CAT_N> bits{}; std::array<uint64_t,CAT_N> syms{}; uint64_t frames=0, bytes=0; };

class Enc {
    uint64_t low_=0; uint32_t range_=0xFFFFFFFFu; uint8_t cache_=0; uint64_t pending_=1; std::vector<uint8_t> out_;
    Stats* st_=nullptr; int cat_=0;
    void shift_low(){
        if(uint32_t(low_)<0xFF000000u || (low_>>32)!=0){
            uint8_t c=cache_; const uint8_t carry=uint8_t(low_>>32);
            do{ out_.push_back(uint8_t(c+carry)); c=0xFFu; }while(--pending_);
            cache_=uint8_t(uint32_t(low_)>>24);
        }
        ++pending_; low_=uint64_t(uint32_t(low_)<<8);
    }
    void normalise(){ while(range_<(1u<<24)){ range_<<=8; shift_low(); } }
public:
    static constexpr bool decoding=false;
    explicit Enc(Stats* st=nullptr):st_(st){ out_.reserve(256); }
    void cat(int c){ cat_=c; }
    void count(){ if(st_) ++st_->syms[size_t(cat_)]; }
    int bit(Prob& s,int b,int limit=LIMIT){
        const uint32_t p=prob12(s), bound=(range_>>12)*p;
        if(st_) st_->bits[size_t(cat_)]-=std::log2(double(b?4096u-p:p)*(1.0/4096.0));
        if(!b) range_=bound; else { low_+=bound; range_-=bound; }
        adapt(s,b,limit); normalise(); return b;
    }
    int raw(int b){
        if(st_) st_->bits[size_t(cat_)]+=1.0;
        range_>>=1; if(b) low_+=range_; normalise(); return b;
    }
    // Ends the stream on the value of the final interval that has the most trailing zero bytes and drops those (the
    // decoder reads zeros past the end), as well as the first byte, which is always zero.
    std::vector<uint8_t> finish(){
        const uint64_t hi=low_+uint64_t(range_)-1u;
        for(int k=3;k>=1;--k){ const uint64_t m=(uint64_t(1)<<(8*k))-1u, v=hi&~m; if(v>=low_){ low_=v; break; } }
        for(int i=0;i<5;++i) shift_low();
        if(out_.empty() || out_[0]!=0u) throw std::runtime_error("side coder: carry into the first byte");
        out_.erase(out_.begin());
        while(!out_.empty() && out_.back()==0u) out_.pop_back();
        if(st_) st_->bytes+=out_.size();
        return std::move(out_);
    }
};

class Dec {
    const uint8_t* p_=nullptr; const uint8_t* e_=nullptr; uint32_t range_=0xFFFFFFFFu, code_=0;
    uint32_t next(){ return p_<e_? uint32_t(*p_++) : 0u; }
    void normalise(){ while(range_<(1u<<24)){ range_<<=8; code_=(code_<<8)|next(); } }
public:
    static constexpr bool decoding=true;
    void init(const uint8_t* p,const uint8_t* e){ p_=p; e_=e; range_=0xFFFFFFFFu; code_=0; for(int i=0;i<4;++i) code_=(code_<<8)|next(); }
    void cat(int){}
    void count(){}
    int bit(Prob& s,int,int limit=LIMIT){
        const uint32_t bound=(range_>>12)*prob12(s); int b;
        if(code_<bound){ range_=bound; b=0; } else { code_-=bound; range_-=bound; b=1; }
        adapt(s,b,limit); normalise(); return b;
    }
    int raw(int){
        range_>>=1; int b=0; if(code_>=range_){ code_-=range_; b=1; }
        normalise(); return b;
    }
    bool done() const { return p_==e_; }   // every byte of the stream was needed
};

// value of nbits bits, most significant bit first, one probability per node (t has 1<<nbits entries, t[0] unused)
template<class C> inline int tree(C& c,Prob* t,int nbits,int v,int limit=LIMIT){
    int m=1;
    for(int i=nbits-1;i>=0;--i){ const int b=c.bit(t[m],(v>>i)&1,limit); m=(m<<1)|b; }
    return m-(1<<nbits);
}
inline int bitlen(uint32_t v){ int n=0; while(v){ ++n; v>>=1; } return n; }

// Predicted value of `bits` bits: residual modulo 2^bits as magnitude class (number of significant bits, context from
// the caller), sign and mantissa. Without a prediction (pr < 0) the value itself, as a tree.
template<int NCTX> struct ResModel {
    std::array<std::array<Prob,16>,NCTX> cls{};
    std::array<std::array<Prob,16>,16> mant{};
    std::array<Prob,4> sign{};
    std::array<Prob,256> raw{};
};
template<class C,int NCTX> inline int code_res(C& c,ResModel<NCTX>& m,int ctx,int sctx,int bits,int q,int pr,int& k_out,int& sign_out){
    const int mask=(1<<bits)-1;
    c.count();
    if(pr<0){ k_out=0; sign_out=0; return tree(c,m.raw.data(),bits,q&mask); }
    int mag=0,k=0,neg=0;
    if(!C::decoding){ int d=(q-pr)&mask; if(d>=(1<<(bits-1))) d-=(1<<bits); neg=d<0; mag=neg?-d:d; k=bitlen(uint32_t(mag)); }
    k=tree(c,m.cls[size_t(ctx)].data(),4,k);
    if(k){
        neg=c.bit(m.sign[size_t(sctx)],neg);
        int mm=1; for(int i=k-2;i>=0;--i){ const int b=c.bit(m.mant[size_t(k)][size_t(i)],(mag>>i)&1); mm=(mm<<1)|b; }
        mag=mm;
    }else{ mag=0; neg=0; }
    k_out=k; sign_out=k?(neg?2:1):0;
    return (pr+(neg?-mag:mag))&mask;
}
// Non-negative symbol (zigzag residual of a step code): magnitude class and mantissa, context from the caller.
template<int NCTX> struct UModel {
    std::array<std::array<Prob,16>,NCTX> cls{};
    std::array<std::array<Prob,16>,16> mant{};
};
template<class C,int NCTX> inline int code_uval(C& c,UModel<NCTX>& m,int ctx,int z){
    c.count();
    const int k=tree(c,m.cls[size_t(ctx)].data(),4,C::decoding?0:bitlen(uint32_t(z)));
    if(k<=1) return k;
    int mm=1; for(int i=k-2;i>=0;--i){ const int b=c.bit(m.mant[size_t(k)][size_t(i)],(z>>i)&1); mm=(mm<<1)|b; }
    return mm;
}
inline int step_class(int z){ return z==0?0:(z<=2?1:2); }   // residual 0, +-1, more

// residual class of a band as context level: 0, 1, 2, 3 (class >= 3), 4 = no residual coded yet
struct Track { std::array<uint8_t,NB> t; Track(){ t.fill(4); } };
template<class C> inline int code_tracked(C& c,ResModel<25>& m,Track& tr,int& left,int j,int bits,int q,int pr){
    int k=0,sg=0;
    q=code_res(c,m,5*left+int(tr.t[size_t(j)]),0,bits,q,pr,k,sg);
    const int lv=pr<0?4:std::min(k,3);
    tr.t[size_t(j)]=uint8_t(lv); left=lv; return q;
}

// Gain codes of the SFC and anti-collapse fields: 8 bits.
constexpr unsigned GAIN_CODE_BITS=8;

// Predictor of the SFC / anti-collapse fields of the top bands: JPEG-LS median edge predictor over the value of the
// band in the frame before and of the band below in this frame; -1 = no prediction (the value is coded as it is).
struct GainPred {
    std::array<int,NB> last{}, prior{}, current{};
    int frame=-1;
    GainPred(){ last.fill(-1); prior.fill(-1); current.fill(-1); }
    void begin_frame(int f){ if(frame==f) return; prior=last; current.fill(-1); frame=f; }
    int predict(int j) const {
        const int t=prior[size_t(j)], a=j?current[size_t(j-1)]:-1, c=j?prior[size_t(j-1)]:-1;
        if(t>=0 && a>=0 && c>=0){ const int planar=t+a-c; return std::clamp(planar,std::min(t,a),std::max(t,a)); }
        if(t>=0) return t;
        if(a>=0) return a;
        return -1;
    }
    void observe(int j,int q){ current[size_t(j)]=q; last[size_t(j)]=q; }
};

// The SGC angle predictor of the older syntax (median edge predictor over time and group), kept as it is.
struct SgcPred {
    std::array<int,NG> last{}, prior{}, current{};
    SgcPred(){ last.fill(-1); prior.fill(-1); current.fill(-1); }
    void begin_frame(){ prior=last; current.fill(-1); }
    int predict(int g) const {
        const int t=prior[size_t(g)], a=g?current[size_t(g-1)]:-1, cc=g?prior[size_t(g-1)]:-1;
        if(t>=0 && a>=0 && cc>=0){ const int z=t+a-cc; return std::clamp(z,std::min(t,a),std::max(t,a)); }
        if(t>=0) return t; if(a>=0) return a; return -1;
    }
    void observe(int g,int q){ current[size_t(g)]=q; last[size_t(g)]=q; }
};

// Side information of one frame.
struct Frame {
    uint8_t bs=0;        // block size, the two syntax bits (low bit: former control bit 0, high bit: former block plane)
    uint8_t ovl=0;       // long overlap at the right boundary (only with the variable-overlap flag 0x0100)
    uint8_t ms=0, is_on=0, mask=0, ifc_any=0;
    uint8_t cpm_on=0, cpm_anchor=0, cpm_band=0, cpm_pos=0;
    uint8_t sgc_any=0; std::array<uint8_t,NG> sgc_on{}, sgc_q{};
    uint8_t is_nib=0; std::array<uint8_t,NB> ang{};
    std::array<uint8_t,NB> gain{}, mode{}, ar1{}, ar2{}, tilt{}, ifc_on{}, ifc_mode{}, ifc_pos{}, ifc_amp{};
};
struct Cfg {
    bool var_ovl=false;
    bool is_suffix=false;     // intensity syntax 4: suffix length and one pooled angle
    int ang_codes=4, ang_bits=6;
    int gain_bits=8, ar_bits=4, tilt_bits=3, ifc_mode_bits=2, ifc_pos_bits=4, ifc_amp_bits=3;
};

struct State {
    // models
    std::array<std::array<Prob,4>,16> bs{};          // [previous block size + 4 * the one before]
    std::array<Prob,32> ovl{};                       // [block size + 4 * previous overlap bit + 8 * previous block size]
    std::array<Prob,8> ms{};                         // [previous M/S + 2 * block size]
    std::array<Prob,4> is_on{};                      // [previous flag + 2 * M/S]
    std::array<Prob,2> mask_any{}, ifc_any{}, cpm{}, sgc_any{};
    std::array<std::array<Prob,2>,NB> mask_bit{};    // [band][bit of the previous frame]
    Prob cpm_anchor{}; std::array<Prob,8> cpm_band{}; std::array<Prob,256> cpm_pos{};
    std::array<std::array<Prob,4>,NG> sgc_on{};      // [group][flag of the previous M/S frame + 2 * flag of the group below]
    std::array<std::array<Prob,8>,9> sgc_q{};        // [prediction, 8 = none]
    std::array<Prob,4> is_nib{};
    ResModel<19> ang{};                              // see code_frame
    ResModel<25> gain{}, ar1{}, ar2{}, tilt{}, ac{}; // [5 * level of the band coded before in the frame + level of the same band before]
    std::array<std::array<Prob,3>,NB> mode{};        // [band][last mode of the band, 2 = none]
    std::array<Prob,NB> ifc_on{};
    std::array<Prob,4> ifc_mode{}; std::array<Prob,16> ifc_pos{}; std::array<Prob,8> ifc_amp{};
    std::array<std::array<Prob,32>,5> size_cls{};
    UModel<(NSTEP/2)*4*3> step{};                    // [(pair of bands * 4 + class of the band below, 3 = none) * 3 + class of the band in the frame before]
    UModel<NLR*3> lr{};                              // [group * 3 + class of the group's last symbol]
    std::array<Prob,3> raw_flag{};
    // history
    uint8_t p_bs=0, pp_bs=0, p_ovl=0, p_ms=0, p_is=0, p_mask=0, p_ifc=0, p_cpm=0, p_sgc_any=0;
    std::array<uint8_t,NG> p_sgc_on{};
    std::array<int,NB> p_ang;
    std::array<uint8_t,NB> p_mode;
    Track tk_gain, tk_ar1, tk_ar2, tk_tilt, tk_ac;
    // predictors, running over the whole file
    GainPred pg, pa1, pa2, pt, pac; SgcPred psgc;
    std::array<uint8_t,NSTEP> step_top{}; int step_below=3;
    std::array<uint8_t,NLR> lr_top{};
    int frame=0, ac_frame=-1, ac_left=4;
    State(){ p_ang.fill(-1); p_mode.fill(2); }
};

// size of another stream of the superframe: number of significant bits as a tree, the rest raw
template<class C> inline uint32_t code_size(C& c,State& s,int which,uint32_t v){
    c.cat(CAT_SIZE); c.count();
    const int n=tree(c,s.size_cls[size_t(which)].data(),5,bitlen(v));
    if(n<=1) return uint32_t(n);
    uint32_t m=1; for(int i=n-2;i>=0;--i) m=(m<<1)|uint32_t(c.raw(int((v>>i)&1u)));
    return m;
}
// a[0] = scale rANS bytes, a[1] = LR rANS bytes, a[2..4] = raw escape bytes of scale / LR / magnitude
template<class C> inline void code_sizes(C& c,State& s,uint32_t* a,bool rans_streams){
    if(rans_streams){ a[0]=code_size(c,s,0,a[0]); a[1]=code_size(c,s,1,a[1]); } else a[0]=a[1]=0u;
    c.cat(CAT_SIZE);
    for(int i=0;i<3;++i){
        const int on=c.bit(s.raw_flag[size_t(i)],a[2+i]!=0u);
        a[2+i]=on?code_size(c,s,2+i,a[2+i]):0u;
    }
}

template<class C> inline void code_frame(C& c,State& s,Frame& f,const Cfg& cfg){
    s.pg.begin_frame(s.frame); s.pa1.begin_frame(s.frame); s.pa2.begin_frame(s.frame); s.pt.begin_frame(s.frame); s.psgc.begin_frame();
    ++s.frame;
    c.cat(CAT_CTRL); c.count();
    f.bs=uint8_t(tree(c,s.bs[size_t(s.p_bs+4*s.pp_bs)].data(),2,f.bs));
    if(cfg.var_ovl) f.ovl=uint8_t(c.bit(s.ovl[size_t(f.bs+4*s.p_ovl+8*s.p_bs)],f.ovl)); else f.ovl=0;
    f.ms=uint8_t(c.bit(s.ms[size_t(s.p_ms+2*f.bs)],f.ms));
    f.is_on=uint8_t(c.bit(s.is_on[size_t(s.p_is+2*f.ms)],f.is_on));
    {
        const int any=c.bit(s.mask_any[size_t(s.p_mask!=0)],f.mask!=0);
        int m=0;
        if(any) for(int j=0;j<NB;++j) m|=c.bit(s.mask_bit[size_t(j)][size_t((s.p_mask>>j)&1)],(f.mask>>j)&1)<<j;
        f.mask=uint8_t(m);
    }
    if(f.mask) f.ifc_any=uint8_t(c.bit(s.ifc_any[size_t(s.p_ifc)],f.ifc_any)); else f.ifc_any=0;
    f.cpm_on=uint8_t(c.bit(s.cpm[size_t(s.p_cpm)],f.cpm_on));
    if(f.cpm_on){
        f.cpm_anchor=uint8_t(c.bit(s.cpm_anchor,f.cpm_anchor));
        if(f.cpm_anchor){ f.cpm_band=uint8_t(tree(c,s.cpm_band.data(),3,f.cpm_band)); f.cpm_pos=uint8_t(tree(c,s.cpm_pos.data(),8,f.cpm_pos)); }
        else { f.cpm_band=0; f.cpm_pos=0; }
    }else{ f.cpm_anchor=0; f.cpm_band=0; f.cpm_pos=0; }
    s.pp_bs=s.p_bs; s.p_bs=f.bs; s.p_ovl=f.ovl; s.p_ms=f.ms; s.p_is=f.is_on; s.p_mask=f.mask; if(f.mask) s.p_ifc=f.ifc_any; s.p_cpm=f.cpm_on;

    if(f.ms){
        c.cat(CAT_SGC);
        f.sgc_any=uint8_t(c.bit(s.sgc_any[size_t(s.p_sgc_any)],f.sgc_any));
        for(int g=0;g<NG;++g){
            int on=0;
            if(f.sgc_any) on=c.bit(s.sgc_on[size_t(g)][size_t(s.p_sgc_on[size_t(g)]+2*(g?f.sgc_on[size_t(g-1)]:0))],f.sgc_on[size_t(g)]);
            f.sgc_on[size_t(g)]=uint8_t(on); s.p_sgc_on[size_t(g)]=uint8_t(on);
            if(on){
                c.count();
                const int pr=s.psgc.predict(g);
                f.sgc_q[size_t(g)]=uint8_t(tree(c,s.sgc_q[size_t(pr<0?8:(pr&7))].data(),3,f.sgc_q[size_t(g)]));
                s.psgc.observe(g,int(f.sgc_q[size_t(g)]));
            }else f.sgc_q[size_t(g)]=0;
        }
        s.p_sgc_any=f.sgc_any;
    }else{ f.sgc_any=0; f.sgc_on.fill(0); f.sgc_q.fill(0); }

    if(f.is_on){
        c.cat(CAT_IS);
        int n=std::min(cfg.ang_codes,NB);
        if(cfg.is_suffix){ f.is_nib=uint8_t(tree(c,s.is_nib.data(),2,f.is_nib)); n=1; } else f.is_nib=0;
        if(cfg.ang_bits<=0) n=0;
        // The lowest code is predicted from its value in the last intensity frame (context: how far that was from
        // the mid axis, where most angles sit), each further code from the code below it in this frame (context:
        // how far its own last value is from that prediction).
        const int L=1<<cfg.ang_bits, mid=(3*L)/4-1;
        const auto wrap=[L](int d){ d&=L-1; return d>=L/2?d-L:d; };
        int below=-1;
        for(int g=0;g<n;++g){
            int k=0,sg=0; const int p=s.p_ang[size_t(g)];
            const int pr=g?below:p;
            const int ctx=g? (p<0?9:4+std::clamp(wrap(p-below),-4,4)) : (p<0?10:14+std::clamp(wrap(p-mid),-4,4));
            const int q=code_res(c,s.ang,ctx,g?1:0,cfg.ang_bits,f.ang[size_t(g)],pr,k,sg);
            f.ang[size_t(g)]=uint8_t(q); s.p_ang[size_t(g)]=q; below=q;
        }
        for(int g=n;g<NB;++g) f.ang[size_t(g)]=0;
    }else{ f.is_nib=0; f.ang.fill(0); }

    if(f.mask){
        c.cat(CAT_SFC);
        int lg=4,l1=4,l2=4,lt=4;
        for(int j=0;j<NB;++j){
            if(!(f.mask&(1u<<j))){ f.gain[size_t(j)]=f.mode[size_t(j)]=f.ar1[size_t(j)]=f.ar2[size_t(j)]=f.tilt[size_t(j)]=0; f.ifc_on[size_t(j)]=f.ifc_mode[size_t(j)]=f.ifc_pos[size_t(j)]=f.ifc_amp[size_t(j)]=0; continue; }
            f.gain[size_t(j)]=uint8_t(code_tracked(c,s.gain,s.tk_gain,lg,j,cfg.gain_bits,f.gain[size_t(j)],s.pg.predict(j))); s.pg.observe(j,int(f.gain[size_t(j)]));
            f.mode[size_t(j)]=uint8_t(c.bit(s.mode[size_t(j)][size_t(s.p_mode[size_t(j)])],f.mode[size_t(j)])); s.p_mode[size_t(j)]=f.mode[size_t(j)];
            if(!f.mode[size_t(j)]){
                f.ar1[size_t(j)]=uint8_t(code_tracked(c,s.ar1,s.tk_ar1,l1,j,cfg.ar_bits,f.ar1[size_t(j)],s.pa1.predict(j))); s.pa1.observe(j,int(f.ar1[size_t(j)]));
                f.ar2[size_t(j)]=uint8_t(code_tracked(c,s.ar2,s.tk_ar2,l2,j,cfg.ar_bits,f.ar2[size_t(j)],s.pa2.predict(j))); s.pa2.observe(j,int(f.ar2[size_t(j)]));
                f.tilt[size_t(j)]=uint8_t(code_tracked(c,s.tilt,s.tk_tilt,lt,j,cfg.tilt_bits,f.tilt[size_t(j)],s.pt.predict(j))); s.pt.observe(j,int(f.tilt[size_t(j)]));
            }else{ f.ar1[size_t(j)]=f.ar2[size_t(j)]=f.tilt[size_t(j)]=0; }
            int on=0;
            if(f.ifc_any) on=c.bit(s.ifc_on[size_t(j)],f.ifc_on[size_t(j)]);
            f.ifc_on[size_t(j)]=uint8_t(on);
            if(on){
                f.ifc_mode[size_t(j)]=uint8_t(tree(c,s.ifc_mode.data(),cfg.ifc_mode_bits,f.ifc_mode[size_t(j)]));
                f.ifc_pos[size_t(j)]=uint8_t(tree(c,s.ifc_pos.data(),cfg.ifc_pos_bits,f.ifc_pos[size_t(j)]));
                f.ifc_amp[size_t(j)]=uint8_t(tree(c,s.ifc_amp.data(),cfg.ifc_amp_bits,f.ifc_amp[size_t(j)]));
            }else{ f.ifc_mode[size_t(j)]=f.ifc_pos[size_t(j)]=f.ifc_amp[size_t(j)]=0; }
        }
    }else{ f.gain.fill(0); f.mode.fill(0); f.ar1.fill(0); f.ar2.fill(0); f.tilt.fill(0); f.ifc_on.fill(0); f.ifc_mode.fill(0); f.ifc_pos.fill(0); f.ifc_amp.fill(0); }
}

// Step code symbol of band b (zigzag residual against the scale predictor, 255 = escape into the raw stream); the
// bands of a frame in rising order, the frames in order.
template<class C> inline int code_step(C& c,State& s,int b,int z){
    c.cat(CAT_STEP);
    if(b==0) s.step_below=3;
    z=code_uval(c,s.step,((b>>1)*4+s.step_below)*3+int(s.step_top[size_t(b)]),z);
    const int cl=step_class(z);
    s.step_below=cl; s.step_top[size_t(b)]=uint8_t(cl); return z;
}
// L/R step ratio symbol of group gi (zigzag residual, 255 = escape)
template<class C> inline int code_lr(C& c,State& s,int gi,int z){
    c.cat(CAT_LR);
    const int g=std::min(gi,NLR-1);
    z=code_uval(c,s.lr,g*3+int(s.lr_top[size_t(g)]),z);
    s.lr_top[size_t(g)]=uint8_t(step_class(z)); return z;
}

// anti-collapse gain of top band j in frame `frame` (index over the whole file)
template<class C> inline int code_ac(C& c,State& s,int frame,int j,int q){
    if(s.ac_frame!=frame){ s.ac_frame=frame; s.ac_left=4; s.pac.begin_frame(frame); }
    c.cat(CAT_AC);
    q=code_tracked(c,s.ac,s.tk_ac,s.ac_left,j,8,q,s.pac.predict(j));
    s.pac.observe(j,q); return q;
}

} // namespace lx_side
