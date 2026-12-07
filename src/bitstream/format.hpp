#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "metadata/metadata.hpp"

namespace vox_beta {
constexpr uint32_t MAGIC = 0x00584f56u; // "VOX\0" little-endian
constexpr uint16_t MAJOR = 0;
constexpr uint16_t MINOR = 48; // v0.64.5 (floor fill up to 88 kbps; 47 = v0.64 to v0.64.4 still decodes); v0.64: TCQ of JPEG 2000 Part 2; TCQ + unary context coder on 2 interleaved rANS states
// v0.41: band step codes live on a 1/2-octave grid (multiples of 8 in the
// 1/16-octave delta table); only grid indices are entropy coded.
constexpr int SCALE_GRID = 8;
// Header flags. The v0.57 encoder writes FLAGS_V057, plus FLAG_MONO for the mono core; the decoder accepts nothing else.
constexpr uint16_t FLAG_BETA       = 0x0001;   // beta / unstable bitstream
constexpr uint16_t FLAG_TCQ        = 0x0008;   // bits 1..3 = 4: coefficient quantiser TCQ (bitstream family of v0.41+)
constexpr uint16_t FLAG_VAR_OVL    = 0x0100;   // variable overlap, half-overlap of the long transition in reserved[1] (v0.46)
constexpr uint16_t FLAG_SIDE_AC    = 0x0200;   // adaptive side information (v0.54)
constexpr uint16_t FLAG_SIDE_STEPS = 0x0400;   // step codes and L/R ratios in the side stream (v0.54)
constexpr uint16_t FLAG_MONO       = 0x0800;   // mono core (v0.57)
constexpr uint16_t FLAGS_V057 = FLAG_BETA|FLAG_TCQ|FLAG_VAR_OVL|FLAG_SIDE_AC|FLAG_SIDE_STEPS;
constexpr uint32_t SAMPLE_RATE = 48000;
constexpr uint16_t CHANNELS = 2;
constexpr uint16_t ERB_BANDS = 48;
constexpr uint16_t SUPERFRAME_FRAMES = 32;

#pragma pack(push,1)
struct Header {
    uint32_t magic = MAGIC;
    uint16_t major = MAJOR;
    uint16_t minor = MINOR;
    uint32_t header_bytes = sizeof(Header);
    uint32_t sample_rate = SAMPLE_RATE;
    uint16_t channels = CHANNELS;
    // v0.31: bits 8..15 are the global future-extension byte. Current
    // encoders MUST write zero and v0.31 decoders reject nonzero values. A
    // future bitstream revision may assign semantics explicitly.
    uint16_t flags = 1; // bit0 = beta/unstable, bits1..3 = lattice family (v0.41: BW,D,Z,PL,TCQ), bit8 = variable overlap (v0.46),
                        // bit9 = adaptive side information (v0.54), bit10 = step codes and L/R ratios in the side stream
                        // (v0.54, only with bit9), bit11 = mono core (v0.57), bits12..15 reserved
    uint64_t total_samples_per_channel = 0;
    uint32_t frame_count = 0;
    uint16_t erb_bands = ERB_BANDS;
    uint16_t superframe_frames = SUPERFRAME_FRAMES;
    float base_delta = 0.0f;
    uint32_t reserved[4]{};
};
struct SuperframeHeader {
    uint16_t frame_count = 0;
    uint16_t reserved = 0;
    uint32_t scale_symbols = 0;
    uint32_t lr_symbols = 0;
    uint32_t class_symbols = 0;
    uint32_t mag_symbols = 0;
    uint32_t scale_rans_bytes = 0;
    uint32_t lr_rans_bytes = 0;
    uint32_t class_rans_bytes = 0;
    uint32_t mag_rans_bytes = 0;
    uint32_t scale_raw_bytes = 0;
    uint32_t lr_raw_bytes = 0;
    uint32_t mag_raw_bytes = 0;
};
#pragma pack(pop)

struct SuperframePacket {
    SuperframeHeader h{};
    std::vector<uint8_t> side;      // 2 bytes/frame: control + packed IS angles
                                    // v0.54, header flag 0x0200: the range-coded side stream of the superframe instead
                                    // (ext/sidecoder.hpp); block_hi and sfc are then empty
    std::vector<uint8_t> block_hi;  // v0.11+: one additional block-size bit/frame, packed LSB-first.
                                    // v0.46, header flag 0x0100: a second bit plane of the same size follows; bit = long
                                    // overlap at the right boundary of the frame (half-overlap in Header::reserved[1])
    // SFC v0.5 payload is bit-packed across the superframe. control[5:3]
    // carries k, the number of active top-8 SFC bands. Each active band carries
    // 7-bit gain + shared stereo AR(2). v0.12 adds 3-bit intraband spectral tilt per active band. v0.13 adds the zero-bit decoder-synchronous SFC Diffuse Guard behind that tilt. v0.14 adds one mode bit per active SFC band: 0 = existing SFC continuation, 1 = decoder-synchronous folding from the immediately preceding decoded ERB band. v0.15 makes this a true pSFC/fSFC syntax split: gain is always coded, then the mode bit; pSFC (mode=0) additionally codes AR(2)+tilt, while fSFC (mode=1) omits those 11 unused bits. The mode payload is followed by one IFC-present bit. If IFC
    // is present, 2-bit Gabor mode + 4-bit position + 3-bit amplitude follow.
    // SuperframeHeader::reserved stores the SFC payload byte count for v0.5.
    std::vector<uint8_t> sfc;
    std::vector<uint8_t> scale_rans, lr_rans, class_rans, mag_rans;
    std::vector<uint8_t> scale_raw, lr_raw, mag_raw;
};

static inline void put_uleb128(std::vector<uint8_t>& out, uint32_t v){
    do { uint8_t b=uint8_t(v&0x7fu); v>>=7; if(v)b|=0x80u; out.push_back(b); } while(v);
}
static inline bool get_uleb128(const uint8_t*& p,const uint8_t* end,uint32_t& v){
    uint32_t x=0; unsigned sh=0;
    while(p<end && sh<=28){uint8_t b=*p++;if(sh==28 && (b&0x70u))return false;x|=uint32_t(b&0x7f)<<sh;if(!(b&0x80)){v=x;return true;}sh+=7;}
    return false;
}


class SfcBitWriter {
    std::vector<uint8_t>& out_;
    uint64_t acc_ = 0;
    unsigned bits_ = 0;
public:
    explicit SfcBitWriter(std::vector<uint8_t>& out):out_(out){out_.clear();}
    void put(uint64_t v,unsigned n){
        if(n>56) throw std::runtime_error("SFC payload too wide");
        if(n==0) return;
        const uint64_t mask=(uint64_t(1)<<n)-1u;
        acc_|=(uint64_t(v)&mask)<<bits_;
        bits_+=n;
        while(bits_>=8){out_.push_back(uint8_t(acc_));acc_>>=8;bits_-=8;}
    }
    void finish(){if(bits_){out_.push_back(uint8_t(acc_));acc_=0;bits_=0;}}
};

class SfcBitReader {
    const uint8_t* p_ = nullptr;
    const uint8_t* end_ = nullptr;
    uint64_t acc_ = 0;
    unsigned bits_ = 0;
public:
    SfcBitReader(const uint8_t* p,const uint8_t* end):p_(p),end_(end){}
    bool get(unsigned n,uint64_t& v){
        if(n>56) return false;
        if(n==0){v=0;return true;}
        while(bits_<n){if(p_>=end_)return false;acc_|=uint64_t(*p_++)<<bits_;bits_+=8;}
        const uint64_t mask=(uint64_t(1)<<n)-1u;
        v=uint64_t(acc_&mask);acc_>>=n;bits_-=n;return true;
    }
    bool done() const { return p_==end_; }
};

class Writer {
    Header hdr_{};
    std::vector<SuperframePacket> packets_;
    lxvoxel::metadata::Metadata metadata_;
    std::function<void(const uint8_t*,size_t,bool)> sink_;
    std::function<void(class Writer&)> on_begin_;
    std::vector<std::vector<uint8_t>> ser_;   // serialized superframes of a streamed encode (reused by write())
public:
    explicit Writer(uint64_t ns,float base_delta,uint32_t frames){hdr_.flags=FLAG_BETA|FLAG_TCQ;hdr_.total_samples_per_channel=ns;hdr_.base_delta=base_delta;hdr_.frame_count=frames;}
    void set_base_delta(float v){hdr_.base_delta=v;}
    void set_var_overlap(int half_overlap){hdr_.flags=uint16_t(hdr_.flags|0x0100u);hdr_.reserved[1]=uint32_t(half_overlap);}
    // v0.51, Header::reserved[2] bits 0..7: upper end of the blind extension above the coded range in units of 100 Hz
    // (0 = none), bits 8..15 / 16..23: its attenuation at the coded edge / at that end in steps of 0.5 dB.
    // Header::reserved[3] bits 0..7: floor fill, level of the pseudo-noise put into coefficients that decoded to zero,
    // in 1/64 of the band step (0 = none), bits 8..15: its lower frequency limit in units of 100 Hz, bit 16: long
    // blocks only. v0.64.5: bits 17..19: bands on each side that enter the channel balance of the fill (0 = only the
    // band itself, so a band without any coefficient gets none), bits 20..27: level in a band without any coefficient
    // of that channel, in 1/64 of the band step (0 = the level of bits 0..7).
    // No header flag. Up to minor 47 bits 17..27 are 0.
    void set_top_extension(int top100,int att0,int att1){hdr_.reserved[2]=(unsigned(top100)&255u)|((unsigned(att0)&255u)<<8)|((unsigned(att1)&255u)<<16);}
    void set_floor_fill(int level64,int fmin100,bool long_only,int ctx=0,int empty64=0){hdr_.reserved[3]=(unsigned(level64)&255u)|((unsigned(fmin100)&255u)<<8)|(long_only?0x10000u:0u)|((unsigned(ctx)&7u)<<17)|((unsigned(empty64)&255u)<<20);}
    bool var_overlap() const {return (hdr_.flags&0x0100u)!=0;}
    // v0.54, flag 0x0200: adaptive side information. SuperframePacket::side holds the range-coded side stream
    // (control fields, block sizes, intensity angles, SGC, SFC, AC gains and the sizes of the scale / LR / escape
    // streams, see ext/sidecoder.hpp); block_hi, sfc and class_rans are empty. Superframe header: 17-bit payload
    // size, then the size of the side stream as 4-bit length n and n-1 mantissa bits, padded to a byte.
    void set_side_ac(){hdr_.flags=uint16_t(hdr_.flags|0x0200u);}
    bool side_ac() const {return (hdr_.flags&0x0200u)!=0;}
    // v0.54, flag 0x0400 (only together with 0x0200): the step codes and the L/R step ratios are part of the side
    // stream as well; scale_rans and lr_rans are empty.
    void set_side_steps(){hdr_.flags=uint16_t(hdr_.flags|0x0400u);}
    // v0.57, flag 0x0800: mono core (mono + PS below 32 kbit/s, or --mono / --ps / a mono song). Every frame is M/S, the S channel carries no coordinates, INF codes
    // one channel; the decoder outputs L = R. Optional parametric stereo in the trailer (entry 0x201, ext/ps.hpp).
    void set_mono(){hdr_.flags=uint16_t(hdr_.flags|0x0800u);}
    bool mono() const {return (hdr_.flags&0x0800u)!=0;}
    bool side_steps() const {return (hdr_.flags&0x0400u)!=0;}
    void set_metadata(lxvoxel::metadata::Metadata metadata){metadata_=std::move(metadata);}
    // One superframe in the file syntax (header bits + payload streams), appended to out.
    void serialize_packet(const SuperframePacket& p,std::vector<uint8_t>& out) const {
            // v0.31 compact superframe framing. Global frame count and the
            // normative 32-frame superframe size make per-superframe frame_count
            // derivable. Symbol counts are also derivable and are not serialized.
            std::vector<uint8_t> ch; ch.reserve(16);
            const uint64_t payload64=uint64_t(p.side.size())+uint64_t(p.block_hi.size())+uint64_t(p.sfc.size())
                +uint64_t(p.scale_rans.size())+uint64_t(p.lr_rans.size())+uint64_t(p.class_rans.size())+uint64_t(p.mag_rans.size())
                +uint64_t(p.scale_raw.size())+uint64_t(p.lr_raw.size())+uint64_t(p.mag_raw.size());
            constexpr uint32_t PAYLOAD_BITS=17u;
            constexpr uint32_t PAYLOAD_LIMIT=uint32_t(1u)<<PAYLOAD_BITS;
            if(payload64>=PAYLOAD_LIMIT){throw std::runtime_error("VOX superframe payload exceeds v0.31 17-bit limit");}
            SfcBitWriter hb(ch);
            hb.put(uint32_t(payload64),PAYLOAD_BITS);
            if(!side_ac()||!p.block_hi.empty()||!p.sfc.empty()||!p.class_rans.empty()||p.side.size()>=32768u||(side_steps()&&(!p.scale_rans.empty()||!p.lr_rans.empty()))){throw std::runtime_error("VOX superframe does not fit the adaptive side syntax");}
            unsigned n=0; for(uint32_t v=uint32_t(p.side.size());v;v>>=1)++n;
            hb.put(n,4u); if(n>1u)hb.put(uint32_t(p.side.size())&((uint32_t(1)<<(n-1u))-1u),n-1u);
            hb.finish();
            out.insert(out.end(),ch.begin(),ch.end());
            for(const auto* v:{&p.side,&p.scale_rans,&p.lr_rans,&p.mag_rans,&p.scale_raw,&p.lr_raw,&p.mag_raw}) out.insert(out.end(),v->begin(),v->end());
    }
    // Size of the audio bitstream (header and superframes, without the metadata trailer) as write() would produce it.
    uint64_t audio_bytes() const {
        uint64_t bytes=sizeof(Header); std::vector<uint8_t> sb;
        for(const auto& p:packets_){ sb.clear(); serialize_packet(p,sb); bytes+=sb.size(); }
        return bytes;
    }
    // v0.55: streaming of the audio bitstream to a sink while the encoder produces it (the in-process INF analysis
    // decodes in a second thread). stream_begin() runs the callback (last header fields), then emits the header;
    // every add() emits its superframe; stream_end() marks the end. Same bytes as write().
    using Sink=std::function<void(const uint8_t*,size_t,bool)>;
    void set_stream(Sink sink,std::function<void(Writer&)> on_begin){ sink_=std::move(sink); on_begin_=std::move(on_begin); }
    bool streaming() const { return bool(sink_); }
    void stream_begin(uint32_t frames){
        if(!sink_) return;
        if(on_begin_) on_begin_(*this);
        Header hh=hdr_; if(hh.frame_count==0) hh.frame_count=frames;
        sink_(reinterpret_cast<const uint8_t*>(&hh),sizeof(hh),false);
    }
    void stream_end(){ if(!sink_) return; sink_(nullptr,0,true); sink_=nullptr; }
    void add(SuperframePacket&& p){
        if(sink_){ std::vector<uint8_t> b; b.reserve(1u<<15); serialize_packet(p,b); sink_(b.data(),b.size(),false); if(ser_.size()==packets_.size()) ser_.push_back(std::move(b)); }
        packets_.push_back(std::move(p));
    }
    uint64_t write(const std::filesystem::path& path) const {
        if(path.native().size()==1 && path.native()[0]=='-'){   // in-memory .voxel (lxvoxel::metadata::memory_vox)
            std::string& m=lxvoxel::metadata::memory_vox(); m.clear();
            auto ap=[&](const void* p,size_t n){ if(n) m.append(static_cast<const char*>(p),n); };
            Header hh=hdr_; if(hh.frame_count==0){uint32_t fc=0;for(const auto& p:packets_)fc+=p.h.frame_count;hh.frame_count=fc;}
            ap(&hh,sizeof(hh));
            if(!ser_.empty() && ser_.size()==packets_.size()){ for(const auto& b:ser_) ap(b.data(),b.size()); }
            else { std::vector<uint8_t> sb; sb.reserve(1u<<16); for(const auto& p:packets_){ sb.clear(); serialize_packet(p,sb); ap(sb.data(),sb.size()); } }
            const uint64_t audio_bytes=m.size();
            const auto t=lxvoxel::metadata::trailer_bytes(audio_bytes,metadata_); ap(t.data(),t.size());
            return audio_bytes;
        }
        // One OS-output buffer per file: collapses the small superframe fwrite() calls into substantially fewer large
        // buffered writes. (Not thread_local: no object with a destructor at thread exit, see MDCT/mdct.hpp, ovl_tab.)
        constexpr size_t OUTPUT_BUFFER_BYTES = 256u * 1024u;
        const std::unique_ptr<char[]> output_buffer =
            std::make_unique_for_overwrite<char[]>(OUTPUT_BUFFER_BYTES);
#if defined(_WIN32)
        FILE* f=nullptr;
        _wfopen_s(&f,path.c_str(),L"wb");
#else
        FILE* f=std::fopen(path.c_str(),"wb");
#endif
        if(!f)throw std::runtime_error("cannot open .voxel for write");
        if(std::setvbuf(f,output_buffer.get(),_IOFBF,OUTPUT_BUFFER_BYTES)!=0){
            std::fclose(f);
            throw std::runtime_error("cannot buffer .voxel output");
        }
        uint64_t bytes=0; auto wr=[&](const void* p,size_t n){if(n&&std::fwrite(p,1,n,f)!=n){std::fclose(f);throw std::runtime_error(".voxel write failed");}bytes+=n;};
        Header hh=hdr_; if(hh.frame_count==0){uint32_t fc=0;for(const auto& p:packets_)fc+=p.h.frame_count;hh.frame_count=fc;}
        wr(&hh,sizeof(hh));
        std::vector<uint8_t> sb; sb.reserve(1u<<16);
        const bool cached=!ser_.empty() && ser_.size()==packets_.size();
        try{ if(cached){ for(const auto& b:ser_) wr(b.data(),b.size()); } else for(const auto& p:packets_){ sb.clear(); serialize_packet(p,sb); wr(sb.data(),sb.size()); } }
        catch(const std::runtime_error& e){ if(std::string(e.what())!=".voxel write failed") std::fclose(f); throw; }
        const uint64_t audio_bytes=bytes;
        try { bytes+=lxvoxel::metadata::write_trailer(f,audio_bytes,metadata_); }
        catch(...){std::fclose(f);throw;}
        if(std::fclose(f)!=0) throw std::runtime_error(".voxel final flush/close failed");
        // Rate control is defined on the encoded audio bitstream, not on cover
        // art or tags. Returning audio_bytes keeps R165 Fast-FBR calibration exact.
        return audio_bytes;
    }
};

} // namespace vox_beta
