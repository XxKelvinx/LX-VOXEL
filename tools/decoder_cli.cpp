// lxvoxel-dec: .voxel -> WAV (float32, or 16/24/32-bit PCM) or raw float32, to a file or to stdout.

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <fcntl.h>
#include <io.h>
#endif
#include "decoder/decoder_core.hpp"
#include "io/wav_writer.hpp"

namespace {

void print_help(std::ostream& out) {
    out << "LX-VOXEL decoder\n"
        << "usage:\n"
        << "  lxvoxel-dec INPUT.voxel [OUTPUT] [options]\n"
        << "  lxvoxel-dec --info INPUT.voxel\n\n"
        << "OUTPUT ending in .wav is a WAV file; any other name is raw interleaved float32 (48 kHz stereo).\n"
        << "Without OUTPUT the audio goes to INPUT.wav next to the input. \"-\" as INPUT reads the .voxel from\n"
        << "stdin, \"-\" as OUTPUT writes to stdout (raw float32, or WAV with --wav).\n\n"
        << "options:\n"
        << "  --bits 16|24|32   WAV with integer PCM of that size instead of float32. Float32 is the decoder's\n"
        << "                    own output and loses nothing; integer PCM clips at full scale\n"
        << "  --no-dither       16 bit only: round without the triangular dither\n"
        << "  --wav, --raw      choose the output type whatever the name says\n"
        << "  --info            print length, bit rate and tags of the file; writes no audio\n"
        << "  --cpu-info        print the selected SSE4.1, AVX2+FMA, or NEON decoder path\n"
        << "Title, artist, album, date, genre, track number, comment and copyright are copied into the WAV file.\n";
}

std::filesystem::path path_from_utf8(const std::string& value) {
    const auto* first = reinterpret_cast<const char8_t*>(value.data());
    return std::filesystem::path(std::u8string(first, first + value.size()));
}

std::string lower_extension(const std::filesystem::path& path) {
    const auto u8 = path.extension().u8string();          // string() throws on Windows for names outside the code page
    std::string extension(u8.begin(), u8.end());
    std::transform(extension.begin(), extension.end(), extension.begin(),
        [](unsigned char value) { return char(std::tolower(value)); });
    return extension;
}

using lxvoxel::metadata::Field;
struct TagName { Field field; const char* info_id; const char* label; };
const TagName tag_names[] = {
    { Field::title, "INAM", "title" }, { Field::artist, "IART", "artist" }, { Field::album, "IPRD", "album" },
    { Field::album_artist, "", "album artist" }, { Field::genre, "IGNR", "genre" }, { Field::date, "ICRD", "date" },
    { Field::track_number, "ITRK", "track" }, { Field::track_total, "", "tracks" }, { Field::disc_number, "", "disc" },
    { Field::disc_total, "", "discs" }, { Field::composer, "", "composer" }, { Field::comment, "ICMT", "comment" },
    { Field::copyright, "ICOP", "copyright" }, { Field::encoder, "", "encoder" },
};

int run(int argc, char** argv) {
    std::vector<std::string> names;
    int bits = 0, force = 0;         // force: 1 = WAV, 2 = raw
    bool dither = true, info = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") { print_help(std::cout); return 0; }
        else if (arg == "--cpu-info") { std::cout << lxvoxel::decoder_cpu_path() << "\n"; return 0; }
        else if (arg == "--bits" && i + 1 < argc) {
            const std::string value = argv[++i];
            if (value == "16") bits = 16; else if (value == "24") bits = 24; else if (value == "32") bits = 32;
            else throw std::runtime_error("--bits takes 16, 24 or 32");
        }
        else if (arg == "--no-dither") dither = false;
        else if (arg == "--wav") force = 1;
        else if (arg == "--raw") force = 2;
        else if (arg == "--info") info = true;
        else if (arg.size() > 1 && arg[0] == '-') throw std::runtime_error("unknown option: " + arg);
        else names.push_back(arg);
    }
    if (names.empty() || names.size() > 2) { print_help(std::cerr); return 2; }

    const bool in_pipe = names[0] == "-";
    std::filesystem::path out_path;
    bool out_pipe = false;
    if (names.size() == 2) {
        out_pipe = names[1] == "-";
        if (!out_pipe) out_path = path_from_utf8(names[1]);
    } else if (!info) {
        if (in_pipe) throw std::runtime_error("name the output (or \"-\" for stdout) when the input is stdin");
        out_path = path_from_utf8(names[0]);
        out_path.replace_extension(".wav");
        // The derived name may be the WAV the .voxel was encoded from; that file is never replaced unasked.
        if (std::filesystem::exists(out_path)) {
            const auto name = out_path.filename().u8string();
            throw std::runtime_error(std::string(name.begin(), name.end()) + " already exists; name the output file to replace it");
        }
    }
    const std::string extension = lower_extension(out_path);
    for (const char* other : { ".flac", ".mp3", ".ogg", ".opus", ".m4a", ".aac", ".aif", ".aiff", ".voxel" })
        if (extension == other) throw std::runtime_error("the decoder writes WAV (.wav) or raw float32 (.f32), not " + extension);
    const bool wav = force == 1 || (force == 0 && (bits != 0 || extension == ".wav" || extension == ".wave"));
    if (force == 2 && bits != 0) throw std::runtime_error("--bits needs WAV output");

    if (in_pipe) {   // whole .voxel from stdin into memory
#if defined(_WIN32)
        _setmode(_fileno(stdin), _O_BINARY);
#endif
        std::string& memory = lxvoxel::metadata::memory_vox();
        memory.clear();
        char buffer[1 << 16];
        size_t n;
        while ((n = std::fread(buffer, 1, sizeof(buffer), stdin)) > 0) memory.append(buffer, n);
    }
    lxvoxel::DecodedAudio decoded;
    lxvoxel::decode_file(path_from_utf8(names[0]), decoded);

    if (info) {
        const double seconds = decoded.sample_rate ? double(decoded.samples_per_channel) / double(decoded.sample_rate) : 0.0;
        char length[64];
        std::snprintf(length, sizeof(length), "%d:%06.3f", int(seconds / 60.0), seconds - 60.0 * int(seconds / 60.0));
        std::cout << "length: " << length << " (" << decoded.samples_per_channel << " samples, "
                  << decoded.sample_rate << " Hz, " << decoded.channels << " channels)\n";
        if (decoded.metadata.average_bitrate_bps)
            std::cout << "bit rate: " << (double(decoded.metadata.average_bitrate_bps) / 1000.0) << " kbit/s\n";
        for (const TagName& tag : tag_names)
            if (const std::string* value = decoded.metadata.find(tag.field)) std::cout << tag.label << ": " << *value << "\n";
        if (decoded.metadata.has_cover)
            std::cout << "cover art: " << decoded.metadata.cover.mime_type << ", " << decoded.metadata.cover.data.size() << " bytes\n";
        if (names.size() < 2) return 0;
    }

    std::ofstream file;
    if (out_pipe) {
#if defined(_WIN32)
        _setmode(_fileno(stdout), _O_BINARY);
#endif
    } else {
        file.open(out_path, std::ios::binary);
        if (!file) throw std::runtime_error("cannot open the output file");
    }
    auto put = [&](const void* data, size_t bytes) {
        if (out_pipe) {
            if (std::fwrite(data, 1, bytes, stdout) != bytes) throw std::runtime_error("short write to stdout");
        } else {
            file.write(static_cast<const char*>(data), std::streamsize(bytes));
            if (!file) throw std::runtime_error("short write to the output file");
        }
    };

    uint64_t written = 0;
    if (wav) {
        lxio::WavFormat format;
        format.rate = decoded.sample_rate;
        format.channels = decoded.channels;
        format.bits = bits;
        format.dither = dither;
        for (const TagName& tag : tag_names)
            if (tag.info_id[0])
                if (const std::string* value = decoded.metadata.find(tag.field)) format.info.emplace_back(tag.info_id, *value);
        const std::string header = lxio::wav_header(format, decoded.samples_per_channel);
        put(header.data(), header.size());
        written += header.size();
        std::vector<uint8_t> block;
        uint32_t state = 0x9E3779B9U;
        const size_t total = size_t(decoded.samples_per_channel) * decoded.channels, step = size_t(1) << 16;
        for (size_t at = 0; at < total; at += step) {
            lxio::wav_samples(format, decoded.pcm.data() + at, std::min(step, total - at), block, state);
            put(block.data(), block.size());
            written += block.size();
        }
        if ((written - header.size()) & 1) { put("", 1); ++written; }
    } else {
        written = decoded.pcm.size() * sizeof(float);
        put(decoded.pcm.data(), size_t(written));
    }
    if (out_pipe) { if (std::fflush(stdout) != 0) throw std::runtime_error("short write to stdout"); }
    else { file.close(); if (!file) throw std::runtime_error("short write to the output file"); }

    (out_pipe ? std::cerr : std::cout) << "decoded samples=" << decoded.samples_per_channel
              << " channels=" << decoded.channels;
    if (wav) (out_pipe ? std::cerr : std::cout) << " wav=" << (bits ? std::to_string(bits) + "-bit PCM" : std::string("float32"))
              << " bytes=" << written << "\n";
    else (out_pipe ? std::cerr : std::cout) << " pcm_f32_bytes=" << written << "\n";
    return 0;
}

int guarded(int argc, char** argv) {
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    } catch (...) {
        std::cerr << "error: unknown fatal exception\n";
        return 3;
    }
}

} // namespace

#if defined(_WIN32)
int wmain(int argc, wchar_t** wide_argv) {
    std::vector<std::string> utf8_args;
    std::vector<char*> argv;
    utf8_args.reserve(size_t(argc));
    for (int i = 0; i < argc; ++i) {
        const int bytes = WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, wide_argv[i], -1, nullptr, 0, nullptr, nullptr);
        if (bytes <= 0) { std::cerr << "error: invalid Unicode command line\n"; return 2; }
        std::string value(size_t(bytes), '\0');
        WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, wide_argv[i], -1, value.data(), bytes, nullptr, nullptr);
        value.resize(size_t(bytes - 1));
        utf8_args.push_back(std::move(value));
    }
    for (auto& value : utf8_args) argv.push_back(value.data());
    return guarded(argc, argv.data());
}
#else
int main(int argc, char** argv) { return guarded(argc, argv); }
#endif
