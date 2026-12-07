#pragma once
#include <cstdint>
#include <filesystem>
#include <functional>
#include <istream>
#include <string>
#include <vector>

#include "container/container.hpp"
#include "metadata/metadata.hpp"

namespace lxvoxel {
// v0.65: one track of a .voxel container inside DecodedAudio::pcm
struct TrackMark {
    uint64_t start = 0, samples = 0;        // first sample and length per channel
    metadata::Metadata metadata;
    std::vector<container::Cover> covers;
};
struct DecodedAudio {
    uint32_t sample_rate = 0;
    uint16_t channels = 0;
    uint64_t samples_per_channel = 0;
    std::vector<float> pcm;
    metadata::Metadata metadata;
    // v0.64.7: optional. Called after every superframe with the number of samples per channel at the start of pcm
    // that are final (later frames no longer add to them), and once more with samples_per_channel at the end.
    // pcm is allocated before the first call. Lets a player start before the whole stream has arrived.
    std::function<void(uint64_t)> progress;
    // v0.65: the tracks of a container, in order and without gaps (empty for a file in the old layout). metadata is
    // that of the first decoded track.
    std::vector<TrackMark> tracks;
    std::string stream_name;
};
// v0.65: decodes one track of a .voxel container (0-based), or all of them back to back when track < 0.
int decode_file_track(const std::filesystem::path& input_path, int track, DecodedAudio& decoded);
int decode_file(const std::filesystem::path& input_path, DecodedAudio& decoded);
int decode_stream(std::istream& input, DecodedAudio& decoded);
// A complete .voxel held in memory (same steps as decode_file). decode_file("-") decodes metadata::memory_vox().
int decode_memory(const std::string& vox, DecodedAudio& decoded);
// v0.64.7: header and superframes from a stream that carries no trailer (a container sends the INF and PS entries
// ahead of the audio). setup.ext_inf / setup.ext_ps take the place of the trailer entries; PS is applied while
// decoding, so decoded.progress counts upmixed samples. Same output bits as decode_file on the .voxel.
int decode_stream_setup(std::istream& input, DecodedAudio& decoded, const metadata::Metadata& setup);
void apply_ps(DecodedAudio& decoded);   // v0.57: called by decode_file; upmix of a mono core with its PS trailer
const char* decoder_cpu_path() noexcept;
}

