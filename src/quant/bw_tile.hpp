#pragma once
// LX-VOXEL v0.41 normative direct-coordinate tiling and frame grammar.
//
// The lattice codes exactly the set of *directly coded* coordinates, which the
// decoder knows before the coefficient stream:
//   band b, channel ch is direct  <=>
//       !(b >= HF0 && SFC(b))                      (SFC/CPM own their bands)
//    && !(ch == 1 && IS enabled && b >= istart)    (intensity bands: one channel)
//    && !(ch == 1 && mono core)                     (v0.57, header flag 0x0800: S is never coded)
//    && (edge[b] < cut(k) || escape(b))            (bands above 16.59 kHz: AC unless escaped)
// Direct bins are gathered per channel in two segments, [0,HF0) and [HF0,48),
// so SFC decisions never re-tile the low segment.  Each segment of n
// coordinates is tiled greedily by L_6 (BW64) blocks and the binary
// decomposition of n mod 64 into L_5..L_0.  Non-direct bins carry q = 0.
#include <array>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <cstdlib>
#include "quant/bw_coset_coder.hpp"

namespace lx_bwtile {

constexpr int BANDS=48, HF0=40, KMAX=1024;
constexpr double CUT_HZ=16590.0;

inline int cut_bins(int k){ return std::clamp(int(std::llround(CUT_HZ*(2.0*double(k))/48000.0)),0,k); }

struct Geom {
    const int* edge;      // ERB edges, BANDS+1 entries
    int k;                // transform size
    int istart;           // first intensity band (BANDS if IS off)
    uint8_t sfc_mask;     // bit j: band HF0+j is SFC
    uint8_t esc_mask;     // bit j: band HF0+j above cut is directly coded
    int cut;              // cut_bins(k)
    int fam;              // lattice family (lx_lattice::Family)
    const int32_t* key;   // per-band step key (scale code, L/R offset); null: one key
    const uint8_t* tfam=nullptr; // encoder: [ch*KMAX+bin] tile codebook (0 = L_m, 1 = 2 D_N)
    bool mono=false;      // v0.57, header flag 0x0800: mono core, channel 1 (S) carries no coordinates at all
};

// Union codebook per tile (BW streams, m >= 2): the Barnes-Wall tile L_m or the
// checkerboard tile 2 D_N on the same integer grid.  L_m wins on dense,
// high-resolution tiles; 2 D_N keeps sparse tiles free of the min-norm-2^m/2
// pattern errors.  Each codebook has its own adaptive model.
struct Models { lx_bwcc::Model bw, d2; };
// research: partner codebook of the union (D = 2D_N, Z = 2Z^N); must match enc/dec
inline int alt_family(){ static const int f=[](){const char*p=::lxvoxel_release_env("LXR_ALT");return p?std::atoi(p):int(lx_lattice::D);}(); return f; }
inline bool has_union(const Geom& g,int m){ return g.fam==lx_lattice::BW && m>=2; }

// Segments: [0,HF0) and [HF0,48); with a key array, additionally split where
// the per-band step key changes (measured worse at 96 kbit/s, kept optional).
// [0,HF0) does not depend on SFC decisions.
inline int segments(const Geom& g,int (*seg)[2]){
    int n=0,start=0;
    for(int b=1;b<=BANDS;++b){
        const bool cut=(b==BANDS)||(b==HF0)||(g.key && g.key[b]!=g.key[b-1]);
        if(cut){ seg[n][0]=start; seg[n][1]=b; ++n; start=b; }
    }
    return n;
}

inline bool is_cut(const Geom& g,int b){ return b>=HF0 && g.edge[b]>=g.cut; }
inline bool is_direct(const Geom& g,int b,int ch){
    if(b>=HF0 && ((g.sfc_mask>>(b-HF0))&1u)) return false;
    if(ch==1 && (g.mono || b>=g.istart)) return false;
    if(is_cut(g,b) && !((g.esc_mask>>(b-HF0))&1u)) return false;
    return true;
}
// Gather direct bins of bands [b0,b1) for channel ch.  Returns count.
inline int gather(const Geom& g,int ch,int b0,int b1,int16_t* bins,uint8_t* band){
    int n=0;
    for(int b=b0;b<b1;++b){
        if(!is_direct(g,b,ch)) continue;
        for(int i=g.edge[b];i<g.edge[b+1];++i){ bins[n]=int16_t(i); band[n]=uint8_t(b); ++n; }
    }
    return n;
}
// Lattice order of the next tile for `rem` remaining coordinates.
#if defined(LXVOXEL_RESEARCH_ENV)
inline int tile_mmax(){ static const int v=[](){const char*p=std::getenv("LXR_MMAX");return p?std::clamp(std::atoi(p),0,6):6;}(); return v; }
#else
constexpr int tile_mmax(){ return 6; }
#endif
inline int next_m(int rem){ return std::min(tile_mmax(),rem>=64?6:(31-__builtin_clz(unsigned(rem)))); }

// Decoder-synchronous temporal history (previous frame's q per channel).
struct History {
    std::array<std::array<int32_t,KMAX>,2> q{};
    std::array<int,2> k{{0,0}};
};

// Per-coordinate temporal state from the previous frame of the same channel and
// transform size: 0 = unavailable, 1 = zero, 2 = |q| sum <= 2, 3 = larger.
template<class QArr>
inline void tile_ctx(const History& h,int ch,int k,const int16_t* bins,const uint8_t* band,int n,uint8_t* grp,uint8_t* tmp,const QArr&){
    const bool same=(h.k[size_t(ch)]==k);
    const auto& pq=h.q[size_t(ch)];
    for(int t=0;t<n;++t){
        const int i=bins[t];
        grp[t]=uint8_t(std::min<int>(lx_bwcc::Model::NG-1,band[t]>>3));
        if(!same){ tmp[t]=0; continue; }
        const int j=std::min(i^1,k-1);
        const int a=std::abs(pq[size_t(i)])+std::abs(pq[size_t(j)]);
        tmp[t]=uint8_t(a==0?1:(a<=2?2:3));
    }
}

struct Cpm { bool on=false; int band=0; int ip=0; int nch=2; };

// ------------------------------------------------------------------ encoder
// qa/qb: final integer coordinates of the frame (non-direct bins are 0 except
// the CPM line).  Returns false if a tile is not a lattice point.
template<class QArr>
inline bool encode_frame(lx_bwcc::Encoder& e,Models& mm,History& h,const Geom& g,
                         const QArr& qa,const QArr& qb,const Cpm& cpm){
    e.reserve(size_t(BANDS)+size_t(2*5)*lx_bwcc::Encoder::EVENTS_PER_COEF);   // escape flags + CPM line
    lx_bwcc::Model& md=mm.bw;
    for(int b=HF0;b<BANDS;++b){
        if(!is_cut(g,b) || ((g.sfc_mask>>(b-HF0))&1u)) continue;
        lx_bwcc::Bit& f=md.esc[size_t(b-HF0)]; const unsigned bit=(g.esc_mask>>(b-HF0))&1u;
        e.put(f.p0(),bit); f.update(bit);
    }
    alignas(64) int16_t bins[KMAX]; alignas(64) uint8_t band[KMAX],grp[KMAX],tmp[KMAX];
    alignas(64) int32_t v[64];
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        int sg[BANDS][2]; const int ns=segments(g,sg);
        for(int si=0;si<ns;++si){
            const int n=gather(g,ch,sg[si][0],sg[si][1],bins,band);
            tile_ctx(h,ch,g.k,bins,band,n,grp,tmp,qa);
            int tst=0;   // TCQ state restarts at every segment
            for(int p=0;p<n;){
                const int m=next_m(n-p), N=1<<m;
                e.reserve(size_t(N)*lx_bwcc::Encoder::EVENTS_PER_COEF+2);
                for(int t=0;t<N;++t) v[t]=q[size_t(bins[p+t])];
                if(g.fam==lx_lattice::TCQ){ if(!lx_bwcc::encode_tcq(e,md,m,v,grp+p,tmp+p,ch,tst)) return false; p+=N; continue; }
                if(has_union(g,m)){
                    const unsigned d2=g.tfam?g.tfam[size_t(ch*KMAX+bins[p])]:0u;
                    lx_bwcc::Bit& f=md.tfam[size_t(m*lx_bwcc::Model::NG+grp[p])]; e.put(f.p0(),d2); f.update(d2);
                    if(d2){ for(int t=0;t<N;++t){ if(v[t]&1) return false; v[t]/=2; }
                        if(!lx_bwcc::encode_vector(e,mm.d2,m,alt_family(),v,grp+p,tmp+p,ch)) return false; p+=N; continue; }
                }
                if(g.fam==lx_lattice::PL) for(int t=0;t<N;++t){ const int32_t qi=lx_lattice::pl_index(v[t]); if(lx_lattice::pl_rec(qi)!=v[t]) return false; v[t]=qi; }
                if(!lx_bwcc::encode_vector(e,md,m,g.fam,v,grp+p,tmp+p,ch)) return false;
                p+=N;
            }
        }
    }
    if(cpm.on){
        const uint8_t gg=uint8_t(std::min<int>(lx_bwcc::Model::NG-1,cpm.band>>3)), t0=0;
        for(int ch=0;ch<cpm.nch;++ch){
            const auto& q=ch?qb:qa;
            for(int t=0;t<5;++t){ const int32_t x=q[size_t(cpm.ip-2+t)]; lx_bwcc::encode_vector(e,md,0,g.fam,&x,&gg,&t0,ch); }
        }
    }
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        for(int i=0;i<g.k;++i) h.q[size_t(ch)][size_t(i)]=q[size_t(i)];
        h.k[size_t(ch)]=g.k;
    }
    return true;
}

// ------------------------------------------------------------------ decoder
// Reads the escape flags first (they complete Geom), then all tiles.
template<class QArr>
inline void decode_frame(lx_bwcc::Decoder& d,Models& mm,History& h,Geom& g,
                         QArr& qa,QArr& qb,const Cpm& cpm){
    g.esc_mask=0;
    lx_bwcc::Model& md=mm.bw;
    for(int b=HF0;b<BANDS;++b){
        if(!is_cut(g,b) || ((g.sfc_mask>>(b-HF0))&1u)) continue;
        lx_bwcc::Bit& f=md.esc[size_t(b-HF0)]; const unsigned bit=d.get(f.p0()); f.update(bit);
        g.esc_mask|=uint8_t(bit<<(b-HF0));
    }
    std::fill(qa.begin(),qa.begin()+g.k,0); std::fill(qb.begin(),qb.begin()+g.k,0);
    alignas(64) int16_t bins[KMAX]; alignas(64) uint8_t band[KMAX],grp[KMAX],tmp[KMAX];
    alignas(64) int32_t v[64];
    for(int ch=0;ch<2;++ch){
        auto& q=ch?qb:qa;
        int sg[BANDS][2]; const int ns=segments(g,sg);
        for(int si=0;si<ns;++si){
            const int n=gather(g,ch,sg[si][0],sg[si][1],bins,band);
            tile_ctx(h,ch,g.k,bins,band,n,grp,tmp,qa);
            int tst=0;
            for(int p=0;p<n;){
                const int m=next_m(n-p), N=1<<m;
                if(g.fam==lx_lattice::TCQ){ lx_bwcc::decode_tcq(d,md,m,v,grp+p,tmp+p,ch,tst); for(int t=0;t<N;++t) q[size_t(bins[p+t])]=v[t]; p+=N; continue; }
                if(has_union(g,m)){
                    lx_bwcc::Bit& f=md.tfam[size_t(m*lx_bwcc::Model::NG+grp[p])]; const unsigned d2=d.get(f.p0()); f.update(d2);
                    if(d2){ lx_bwcc::decode_vector(d,mm.d2,m,alt_family(),v,grp+p,tmp+p,ch); for(int t=0;t<N;++t) q[size_t(bins[p+t])]=2*v[t]; p+=N; continue; }
                }
                lx_bwcc::decode_vector(d,md,m,g.fam,v,grp+p,tmp+p,ch);
                if(g.fam==lx_lattice::PL) for(int t=0;t<N;++t) v[t]=lx_lattice::pl_rec(v[t]);
                for(int t=0;t<N;++t) q[size_t(bins[p+t])]=v[t];
                p+=N;
            }
        }
    }
    if(cpm.on){
        const uint8_t gg=uint8_t(std::min<int>(lx_bwcc::Model::NG-1,cpm.band>>3)), t0=0;
        for(int ch=0;ch<cpm.nch;++ch){
            auto& q=ch?qb:qa;
            for(int t=0;t<5;++t){ int32_t x; lx_bwcc::decode_vector(d,md,0,g.fam,&x,&gg,&t0,ch); q[size_t(cpm.ip-2+t)]=x; }
        }
    }
    for(int ch=0;ch<2;++ch){
        const auto& q=ch?qb:qa;
        for(int i=0;i<g.k;++i) h.q[size_t(ch)][size_t(i)]=q[size_t(i)];
        h.k[size_t(ch)]=g.k;
    }
}

} // namespace lx_bwtile
