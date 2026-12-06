#pragma once
#include <cstdint>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>

#include "metadata/metadata.hpp"

namespace lxvoxel {
struct DecodedAudio {
    uint32_t sample_rate = 0;
    uint16_t channels = 0;
    uint64_t samples_per_channel = 0;
    std::vector<float> pcm;
    metadata::Metadata metadata;
};
int decode_file(const std::filesystem::path& input_path, DecodedAudio& decoded);
int decode_stream(std::istream& input, DecodedAudio& decoded);
// A complete .voxel held in memory (same steps as decode_file). decode_file("-") decodes metadata::memory_vox().
int decode_memory(const std::string& vox, DecodedAudio& decoded);
void apply_ps(DecodedAudio& decoded);   // v0.57: called by decode_file; upmix of a mono core with its PS trailer
const char* decoder_cpu_path() noexcept;
}

