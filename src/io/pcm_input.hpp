#pragma once

// Container readers of the encoder's input: FLAC, WAV (RIFF, RF64/BW64) and AIFF/AIFF-C. All of them are plain
// C++ without any library or operating-system decoder, so the same files open on Windows, Linux and macOS.
// They decode a complete file held in memory to interleaved float at the file's own rate and channel count;
// src/io/audio_input.cpp turns that into the codec's 48-kHz stereo contract (LXSRC).

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace lxio {

struct DecodedPcm {
    uint32_t rate = 0;
    uint16_t channels = 0;
    uint16_t bits = 0;            // bits per sample in the file
    bool is_float = false;        // the file stores floating point samples
    std::vector<float> interleaved;
    // Text tags of WAV (LIST/INFO) and AIFF (NAME, AUTH, ...) under Vorbis-comment keys (TITLE, ARTIST, ...).
    // FLAC tags and cover art are read by lxvoxel::metadata::read_flac.
    std::vector<std::pair<std::string, std::string>> tags;
    // The ID3v2 tag of an "id3 " / "ID3 " chunk as it is (read by lxvoxel::metadata::read_id3v2): text and pictures.
    std::vector<uint8_t> id3;
};

// Throws std::runtime_error unless the layout is one the encoder takes: mono or stereo, 8 to 384 kHz.
void check_layout(const char* format, unsigned channels, double rate);

DecodedPcm decode_flac(const uint8_t* data, size_t size);
DecodedPcm decode_wav(const uint8_t* data, size_t size);
DecodedPcm decode_aiff(const uint8_t* data, size_t size);

} // namespace lxio
