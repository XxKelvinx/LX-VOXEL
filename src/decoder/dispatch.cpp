#include "decoder/decoder_core.hpp"
#include "dsp/cpu_dispatch.hpp"
#include "ext/efx.hpp"
#include "ext/ps.hpp"

#include <cstdlib>

#include <fstream>
#include <sstream>
#include <stdexcept>

namespace lx_efx { Control& control(){ static Control c; return c; } }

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

int decode_memory(const std::string& vox, DecodedAudio& decoded){
    std::istringstream input(vox, std::ios::in | std::ios::binary);
    const bool analysing=lx_efx::control().mode==lx_efx::ANALYSE;
    if(!analysing){
        const auto pre=metadata::read_vox(input,0,48000);
        input.clear(); input.seekg(0,std::ios::beg);
        if(!pre.ext_efx.empty()) lx_efx::begin_apply(pre.ext_efx); else { lx_efx::control().mode=lx_efx::OFF; ++lx_efx::control().gen; }
    }
    const int result=decode_stream(input,decoded);
    if(!analysing) lx_efx::control().mode=lx_efx::OFF;
    decoded.metadata=metadata::read_vox(input,decoded.samples_per_channel,decoded.sample_rate);
    if(!analysing) apply_ps(decoded);
    return result;
}

int decode_file(const std::filesystem::path& input_path, DecodedAudio& decoded){
    if(input_path.native().size()==1 && input_path.native()[0]=='-') return decode_memory(metadata::memory_vox(),decoded);
    std::ifstream input(input_path,std::ios::binary);
    if(!input) throw std::runtime_error("cannot open input");
    // EFX low-rate extension lives in the trailer; it must be known before decoding.
    // An encoder-side ANALYSE pass (in-process) is left untouched.
    const bool analysing=lx_efx::control().mode==lx_efx::ANALYSE;
    if(!analysing){
        const auto pre=metadata::read_vox(input_path,0,48000);
        if(!pre.ext_efx.empty()) lx_efx::begin_apply(pre.ext_efx); else { lx_efx::control().mode=lx_efx::OFF; ++lx_efx::control().gen; }
    }
    const int result=decode_stream(input,decoded);
    if(!analysing) lx_efx::control().mode=lx_efx::OFF;
    decoded.metadata=metadata::read_vox(input_path,decoded.samples_per_channel,decoded.sample_rate);
    if(!analysing) apply_ps(decoded);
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
