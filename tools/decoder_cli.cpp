#include <cstdio>
#include <fstream>
#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#endif
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include "decoder/decoder_core.hpp"

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--cpu-info") {
        std::cout << lxvoxel::decoder_cpu_path() << "\n";
        return 0;
    }
    if (argc < 3) {
        std::cerr << "usage: lxvoxel-dec input.voxel output.f32\n";
        return 2;
    }
    try {
        const bool in_pipe = std::string(argv[1]) == "-", out_pipe = std::string(argv[2]) == "-";
        if (in_pipe) {   // whole .voxel from stdin into memory
#if defined(_WIN32)
            _setmode(_fileno(stdin), _O_BINARY);
#endif
            std::string& m = lxvoxel::metadata::memory_vox(); m.clear();
            char buf[1 << 16]; size_t n;
            while ((n = std::fread(buf, 1, sizeof(buf), stdin)) > 0) m.append(buf, n);
        }
        lxvoxel::DecodedAudio decoded;
        lxvoxel::decode_file(
            std::filesystem::path(std::u8string(reinterpret_cast<const char8_t*>(argv[1]))),
            decoded);
        if (out_pipe) {
#if defined(_WIN32)
            _setmode(_fileno(stdout), _O_BINARY);
#endif
            const size_t bytes = decoded.pcm.size() * sizeof(float);
            if (std::fwrite(decoded.pcm.data(), 1, bytes, stdout) != bytes || std::fflush(stdout) != 0)
                throw std::runtime_error("short PCM stdout write");
        } else {
        std::ofstream out(argv[2], std::ios::binary);
        if (!out) throw std::runtime_error("cannot open PCM output");
        out.write(reinterpret_cast<const char*>(decoded.pcm.data()),
                  std::streamsize(decoded.pcm.size() * sizeof(float)));
        if (!out) throw std::runtime_error("short PCM output write");
        }
        (out_pipe ? std::cerr : std::cout) << "decoded samples=" << decoded.samples_per_channel
                  << " channels=" << decoded.channels
                  << " pcm_f32_bytes=" << (decoded.pcm.size() * sizeof(float)) << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    } catch (...) {
        std::cerr << "error: unknown fatal exception\n";
        return 3;
    }
}

