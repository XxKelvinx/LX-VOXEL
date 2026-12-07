#include "decoder/decoder_core.hpp"
#include "dsp/cpu_dispatch.hpp"
#include "ext/inf.hpp"
#include "ext/ps.hpp"
#include "container/lx_track.hpp"

#include <cstdlib>

#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>

namespace lx_inf { Control& control(){ static Control c; return c; } }

namespace lxvoxel {

#if defined(__i386__) || defined(__x86_64__) || defined(_M_IX86) || defined(_M_X64)
int decode_stream_sse41(std::istream&, DecodedAudio&);
int decode_stream_avx2(std::istream&, DecodedAudio&);
#elif defined(__aarch64__) || defined(_M_ARM64) || defined(__arm__) || defined(_M_ARM)
int decode_stream_neon(std::istream&, DecodedAudio&);
#endif

using DecodeStreamFn = int(*)(std::istream&, DecodedAudio&);

static DecodeStreamFn select_decoder() noexcept {
#if defined(__i386__) || defined(__x86_64__) || defined(_M_IX86) || defined(_M_X64)
    return lx_cpu::best_path()==lx_cpu::Path::AVX2_FMA
        ? &decode_stream_avx2 : &decode_stream_sse41;
#else
    return &decode_stream_neon;
#endif
}

int decode_stream(std::istream& input, DecodedAudio& decoded){
    static const DecodeStreamFn fn=select_decoder();
    return fn(input,decoded);
}

// v0.65: the tracks of a container, decoded one after the other into one gapless PCM buffer.
static int decode_container(const container::File& f, int track, DecodedAudio& decoded){
    const bool analysing=lx_inf::control().mode==lx_inf::ANALYSE;
    std::vector<const container::Track*> sel;
    if(track>=0){ if(size_t(track)>=f.tracks.size()) throw std::runtime_error("no track "+std::to_string(track+1)+" in the .voxel container"); sel.push_back(&f.tracks[size_t(track)]); }
    else for(const auto& t:f.tracks) sel.push_back(&t);
    decoded.pcm.clear(); decoded.tracks.clear(); decoded.stream_name=f.stream.name;
    uint64_t total=0; int result=0;
    for(const auto* t:sel){
        if(!t->complete){
            if(sel.size()==1) throw std::runtime_error("track "+std::to_string(t->info.serial)+" of the .voxel container is incomplete");
            // a damaged track in an album: silence of its length keeps every later track at its place
            std::fprintf(stderr,"warning: track %u of the .voxel container is damaged and is replaced by silence\n",unsigned(t->info.serial));
            TrackMark mk; mk.start=total; mk.samples=t->info.samples; container::metadata_from_track(*t,mk.metadata); mk.covers=t->covers;
            decoded.sample_rate=t->info.sample_rate; decoded.channels=t->info.channels;
            decoded.pcm.resize(decoded.pcm.size()+size_t(t->info.samples)*2u,0.0f);
            total+=t->info.samples;
            decoded.tracks.push_back(std::move(mk));
            continue;
        }
        const std::vector<uint8_t> raw=container::lx_stream(*t);
        std::istringstream in(std::string(reinterpret_cast<const char*>(raw.data()),raw.size()),std::ios::in|std::ios::binary);
        DecodedAudio one;
        metadata::Metadata m; container::metadata_from_track(*t,m);
        if(!analysing){ if(!m.ext_inf.empty()) lx_inf::begin_apply(m.ext_inf); else { lx_inf::control().mode=lx_inf::OFF; ++lx_inf::control().gen; } }
        try { result=decode_stream(in,one); } catch(...) { if(!analysing) lx_inf::control().mode=lx_inf::OFF; throw; }
        if(!analysing) lx_inf::control().mode=lx_inf::OFF;
        one.metadata=m;
        if(!analysing) apply_ps(one);
        TrackMark mk; mk.start=total; mk.samples=one.samples_per_channel; mk.metadata=m; mk.covers=t->covers;
        if(sel.size()==1){ decoded.sample_rate=one.sample_rate; decoded.channels=one.channels; decoded.pcm=std::move(one.pcm); }
        else { decoded.sample_rate=one.sample_rate; decoded.channels=one.channels; decoded.pcm.insert(decoded.pcm.end(),one.pcm.begin(),one.pcm.end()); }
        total+=one.samples_per_channel;
        decoded.tracks.push_back(std::move(mk));
    }
    decoded.samples_per_channel=total;
    decoded.metadata=decoded.tracks.front().metadata;
    return result;
}
static int decode_container_bytes(const uint8_t* p,size_t n,int track,DecodedAudio& decoded){
    container::File f; std::string err;
    if(!container::parse(p,n,f,err)) throw std::runtime_error(err);
    return decode_container(f,track,decoded);
}

int decode_memory(const std::string& vox, DecodedAudio& decoded){
    if(container::is_container(reinterpret_cast<const uint8_t*>(vox.data()),vox.size()))
        return decode_container_bytes(reinterpret_cast<const uint8_t*>(vox.data()),vox.size(),-1,decoded);
    std::istringstream input(vox, std::ios::in | std::ios::binary);
    const bool analysing=lx_inf::control().mode==lx_inf::ANALYSE;
    if(!analysing){
        const auto pre=metadata::read_vox(input,0,48000);
        input.clear(); input.seekg(0,std::ios::beg);
        if(!pre.ext_inf.empty()) lx_inf::begin_apply(pre.ext_inf); else { lx_inf::control().mode=lx_inf::OFF; ++lx_inf::control().gen; }
    }
    const int result=decode_stream(input,decoded);
    if(!analysing) lx_inf::control().mode=lx_inf::OFF;
    decoded.metadata=metadata::read_vox(input,decoded.samples_per_channel,decoded.sample_rate);
    if(!analysing) apply_ps(decoded);
    return result;
}

int decode_file_track(const std::filesystem::path& input_path, int track, DecodedAudio& decoded){
    std::string bytes;
    if(input_path.native().size()==1 && input_path.native()[0]=='-') bytes=metadata::memory_vox();
    else { std::ifstream in(input_path,std::ios::binary); if(!in) throw std::runtime_error("cannot open input");
        bytes.assign(std::istreambuf_iterator<char>(in),std::istreambuf_iterator<char>()); }
    const auto* p=reinterpret_cast<const uint8_t*>(bytes.data());
    if(container::is_container(p,bytes.size())) return decode_container_bytes(p,bytes.size(),track,decoded);
    if(track>0) throw std::runtime_error("a .voxel in the old layout has one track");
    return decode_memory(bytes,decoded);
}

int decode_file(const std::filesystem::path& input_path, DecodedAudio& decoded){
    if(input_path.native().size()==1 && input_path.native()[0]=='-') return decode_memory(metadata::memory_vox(),decoded);
    std::ifstream input(input_path,std::ios::binary);
    if(!input) throw std::runtime_error("cannot open input");
    {   // v0.65: container
        uint8_t magic[4]{}; input.read(reinterpret_cast<char*>(magic),4); const bool c=input.gcount()==4 && container::is_container(magic,4);
        input.clear(); input.seekg(0,std::ios::beg);
        if(c){ const std::string bytes((std::istreambuf_iterator<char>(input)),std::istreambuf_iterator<char>());
            return decode_container_bytes(reinterpret_cast<const uint8_t*>(bytes.data()),bytes.size(),-1,decoded); }
    }
    // INF low-rate extension lives in the trailer; it must be known before decoding.
    // An encoder-side ANALYSE pass (in-process) is left untouched.
    const bool analysing=lx_inf::control().mode==lx_inf::ANALYSE;
    if(!analysing){
        const auto pre=metadata::read_vox(input_path,0,48000);
        if(!pre.ext_inf.empty()) lx_inf::begin_apply(pre.ext_inf); else { lx_inf::control().mode=lx_inf::OFF; ++lx_inf::control().gen; }
    }
    const int result=decode_stream(input,decoded);
    if(!analysing) lx_inf::control().mode=lx_inf::OFF;
    decoded.metadata=metadata::read_vox(input_path,decoded.samples_per_channel,decoded.sample_rate);
    if(!analysing) apply_ps(decoded);
    return result;
}

int decode_stream_setup(std::istream& input, DecodedAudio& decoded, const metadata::Metadata& setup){
    if(!setup.ext_inf.empty()) lx_inf::begin_apply(setup.ext_inf); else { lx_inf::control().mode=lx_inf::OFF; ++lx_inf::control().gen; }
    const auto user=decoded.progress;
    lx_ps::Upmix up; bool ps_on=false, ps_init=false;
    decoded.progress=[&](uint64_t avail){
        if(!ps_init){ ps_init=true; ps_on=!setup.ext_ps.empty() && decoded.channels==2; if(ps_on) up.init(setup.ext_ps,size_t(decoded.samples_per_channel)); }
        uint64_t fin=avail;
        if(ps_on) fin=up.run(decoded.pcm.data(),size_t(avail));
        if(user) user(fin);
    };
    int result=0;
    try { result=decode_stream(input,decoded); } catch(...) { lx_inf::control().mode=lx_inf::OFF; decoded.progress=user; throw; }
    lx_inf::control().mode=lx_inf::OFF;
    decoded.progress=user;
    decoded.metadata.ext_inf=setup.ext_inf; decoded.metadata.ext_ps=setup.ext_ps;
    return result;
}

// v0.57: parametric stereo of a mono-core file (trailer entry 0x201), applied to the decoded core.
void apply_ps(DecodedAudio& decoded){
    if(decoded.metadata.ext_ps.empty() || decoded.channels!=2 || decoded.pcm.size()!=size_t(decoded.samples_per_channel)*2u) return;
    lx_ps::apply(decoded.metadata.ext_ps,decoded.pcm.data(),size_t(decoded.samples_per_channel));
}

const char* decoder_cpu_path() noexcept {
    static const lx_cpu::Path path=lx_cpu::best_path();
    return lx_cpu::name(path);
}

} // namespace lxvoxel
