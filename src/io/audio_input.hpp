#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <utility>
#include <vector>

namespace lxio {

enum class InputFormat { raw, flac, wav, aiff };

struct AudioInput {
    uint32_t sample_rate = 48000;
    uint16_t channels = 2;
    std::vector<float> interleaved;
    uint32_t source_rate = 48000;     // rate and channels of the file before conversion
    uint16_t source_channels = 2;
    InputFormat format = InputFormat::raw;
    uint16_t source_bits = 32;        // bits per sample of the file
    bool source_float = true;
    // text tags of WAV and AIFF files under Vorbis-comment keys; FLAC tags come from metadata::read_flac
    std::vector<std::pair<std::string, std::string>> tags;
    // ID3v2 tag of WAV and AIFF files (chunk "id3 " or "ID3 "), raw; see lxvoxel::metadata::read_id3v2
    std::vector<uint8_t> id3;
};

const char* format_name(InputFormat format) noexcept;

// True for "-" (stdin) and for names that stand for raw 48-kHz stereo float32: .f32, .raw, .pcm, .bin, .dat or
// no extension. Such inputs keep the positional RECON/OUTPUT arguments of the raw workflow.
bool is_raw_path(const std::filesystem::path& path);

// Reads FLAC, WAV (RIFF, RF64/BW64) or AIFF/AIFF-C, recognised by their first bytes and decoded by the code in
// this directory on every platform, and converts mono or stereo at 8 to 384 kHz to the codec's fixed 48-kHz
// stereo float contract with LXSRC (src/io/lxsrc). The same goes for stdin ("-"). Anything else is taken as raw
// interleaved float32 at 48 kHz stereo if the name says so (see is_raw_path); other names are refused.
AudioInput read_audio_input(const std::filesystem::path& path);

} // namespace lxio
