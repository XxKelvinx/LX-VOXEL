#include "io/audio_input.hpp"
#include "io/pcm_input.hpp"
#include "lxsrc/lxsrc.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <thread>
#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#endif

namespace lxio {
namespace {

std::string lower_extension(const std::filesystem::path& path) {
    const auto u8 = path.extension().u8string();          // string() throws on Windows for names outside the code page
    std::string extension(u8.begin(), u8.end());
    std::transform(extension.begin(), extension.end(), extension.begin(),
        [](unsigned char value) { return char(std::tolower(value)); });
    return extension;
}

bool is_stdin(const std::filesystem::path& path) {
    return path.native().size() == 1 && path.native()[0] == '-';
}

// Interleaved mono or stereo at fs_in -> interleaved stereo at 48 kHz. Mono is doubled first; the rate is
// converted with LXSRC (src/io/lxsrc, spectral resampler, ~150 dB), its blocks spread over `threads` threads.
std::vector<float> to_48k_stereo(std::vector<float>&& in, unsigned channels, long fs_in, unsigned threads) {
    std::vector<float> x;
    if (channels == 1) {
        x.resize(in.size() * 2);
        for (size_t i = 0; i < in.size(); ++i) x[2 * i] = x[2 * i + 1] = in[i];
        std::vector<float>().swap(in);
    } else {
        x = std::move(in);
    }
    if (fs_in == 48000) return x;
    const long nin = long(x.size() / 2);
    lxsrc* s = lxsrc_create(fs_in, 48000, nullptr);
    if (!s) throw std::runtime_error("LXSRC: unsupported sample rate");
    std::vector<float> y(size_t(lxsrc_offline_frames(s, nin)) * 2 + 2);
    const long nblk = lxsrc_offline_blocks(s, nin);
    const long nt = std::max(1L, std::min<long>(long(threads), nblk));
    std::vector<std::thread> pool;
    for (long t = 0; t < nt; ++t) {
        const long b0 = nblk * t / nt, b1 = nblk * (t + 1) / nt;
        pool.emplace_back([=, &x, &y] { lxsrc_offline_range(s, x.data(), nin, y.data(), b0, b1); });
    }
    for (auto& th : pool) th.join();
    y.resize(size_t(lxsrc_offline_frames(s, nin)) * 2);
    lxsrc_destroy(s);
    return y;
}

// The whole input in memory. The bytes live in float storage so that raw float32 input needs no second copy.
struct Bytes {
    std::vector<float> store;
    size_t size = 0;
    const uint8_t* data() const noexcept { return reinterpret_cast<const uint8_t*>(store.data()); }
};

Bytes read_file(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open the input file");
    in.seekg(0, std::ios::end);
    const std::streamoff length = in.tellg();
    in.seekg(0, std::ios::beg);
    if (length < 0) throw std::runtime_error("cannot read the input file");
    Bytes bytes;
    bytes.size = size_t(length);
    bytes.store.resize((bytes.size + 3) / 4);
    in.read(reinterpret_cast<char*>(bytes.store.data()), length);
    if (in.gcount() != length) throw std::runtime_error("short read of the input file");
    return bytes;
}

Bytes read_stdin() {
#if defined(_WIN32)
    _setmode(_fileno(stdin), _O_BINARY);
#endif
    std::string all;
    std::vector<char> buf(size_t(1) << 20);
    size_t n;
    while ((n = std::fread(buf.data(), 1, buf.size(), stdin)) > 0) all.append(buf.data(), n);
    Bytes bytes;
    bytes.size = all.size();
    bytes.store.resize((bytes.size + 3) / 4);
    if (!all.empty()) std::memcpy(bytes.store.data(), all.data(), all.size());
    return bytes;
}

// Length of an ID3v2 tag in front of the audio (some taggers put one before the FLAC signature).
size_t id3v2_length(const uint8_t* d, size_t size) {
    if (size < 10 || d[0] != 'I' || d[1] != 'D' || d[2] != '3') return 0;
    if ((d[6] | d[7] | d[8] | d[9]) & 0x80) return 0;
    const size_t body = (size_t(d[6]) << 21) | (size_t(d[7]) << 14) | (size_t(d[8]) << 7) | d[9];
    const size_t total = 10 + body + ((d[5] & 0x10) ? 10 : 0);
    return total <= size ? total : 0;
}

bool has(const uint8_t* d, size_t size, size_t at, const char* id) {
    return size >= at + 4 && std::memcmp(d + at, id, 4) == 0;
}

} // namespace

const char* format_name(InputFormat format) noexcept {
    switch (format) {
        case InputFormat::flac: return "FLAC";
        case InputFormat::wav: return "WAV";
        case InputFormat::aiff: return "AIFF";
        default: return "raw float32";
    }
}

bool is_raw_path(const std::filesystem::path& path) {
    if (is_stdin(path)) return true;
    const std::string extension = lower_extension(path);
    return extension.empty() || extension == ".f32" || extension == ".raw" || extension == ".pcm"
        || extension == ".bin" || extension == ".dat";
}

AudioInput read_audio_input(const std::filesystem::path& path) {
    Bytes bytes = is_stdin(path) ? read_stdin() : read_file(path);
    const size_t skip = id3v2_length(bytes.data(), bytes.size);
    const uint8_t* d = bytes.data() + skip;
    const size_t size = bytes.size - skip;

    AudioInput input;
    DecodedPcm pcm;
    if (has(d, size, 0, "fLaC")) { input.format = InputFormat::flac; pcm = decode_flac(d, size); }
    else if ((has(d, size, 0, "RIFF") || has(d, size, 0, "RF64") || has(d, size, 0, "BW64")) && has(d, size, 8, "WAVE")) {
        input.format = InputFormat::wav; pcm = decode_wav(d, size);
    } else if (has(d, size, 0, "FORM") && (has(d, size, 8, "AIFF") || has(d, size, 8, "AIFC"))) {
        input.format = InputFormat::aiff; pcm = decode_aiff(d, size);
    } else {
        if (has(d, size, 0, "OggS")) throw std::runtime_error("Ogg input is not supported; use FLAC, WAV or AIFF");
        if (!is_raw_path(path))
            throw std::runtime_error("unknown input format: expected FLAC, WAV or AIFF, or raw 48-kHz stereo float32 "
                                     "named .f32");
        if (bytes.size % (2 * sizeof(float)) != 0)
            throw std::runtime_error("raw float input has an incomplete stereo frame");
        input.interleaved = std::move(bytes.store);
        return input;
    }
    std::vector<float>().swap(bytes.store);
    if (pcm.interleaved.empty())
        throw std::runtime_error(std::string(format_name(input.format)) + " input contains no audio");
    input.source_rate = pcm.rate;
    input.source_channels = pcm.channels;
    input.source_bits = pcm.bits;
    input.source_float = pcm.is_float;
    input.tags = std::move(pcm.tags);
    input.id3 = std::move(pcm.id3);
    const unsigned hw = std::thread::hardware_concurrency();
    const unsigned threads = hw > 1 ? hw - 1 : 1;   // keep one core free
    input.interleaved = to_48k_stereo(std::move(pcm.interleaved), pcm.channels, long(pcm.rate), threads);
    return input;
}

} // namespace lxio
