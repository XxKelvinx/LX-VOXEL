#pragma once

#include <cstdint>
#include <filesystem>
#include <vector>

namespace lxio {

struct AudioInput {
    uint32_t sample_rate = 48000;
    uint16_t channels = 2;
    std::vector<float> interleaved;
    uint32_t source_rate = 48000;     // rate and channels of the file before conversion
    uint16_t source_channels = 2;
};

bool is_flac_path(const std::filesystem::path& path);

// FLAC is decoded at its own rate (mono or stereo) and converted to the codec's fixed 48-kHz stereo float
// contract with LXSRC (src/io/lxsrc). Raw .f32 input retains the existing interleaved format.
AudioInput read_audio_input(const std::filesystem::path& path);

} // namespace lxio
