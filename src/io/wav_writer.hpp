#pragma once

// WAV writer of the decoder's command-line tool: float32 (the decoder's own output, nothing lost) or integer PCM
// of 16, 24 or 32 bits. Above 4 GiB the file is RF64. Optional tags go into a LIST/INFO chunk.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace lxio {

struct WavFormat {
    uint32_t rate = 48000;
    uint16_t channels = 2;
    int bits = 0;                 // 0 = float32; 16, 24 or 32 = integer PCM
    bool dither = true;           // 16 bit only: triangular dither of one step before rounding
    std::vector<std::pair<std::string, std::string>> info;   // INFO id ("INAM", ...) and text
};

namespace wav_detail {
inline void put16(std::string& s, uint32_t v) { s.push_back(char(v & 255)); s.push_back(char((v >> 8) & 255)); }
inline void put32(std::string& s, uint32_t v) { put16(s, v & 0xFFFFU); put16(s, v >> 16); }
inline void put64(std::string& s, uint64_t v) { put32(s, uint32_t(v)); put32(s, uint32_t(v >> 32)); }
}

// Everything in front of the sample data, for `frames` sample frames.
inline std::string wav_header(const WavFormat& f, uint64_t frames) {
    using namespace wav_detail;
    const bool is_float = f.bits == 0;
    const uint32_t bytes = is_float ? 4U : uint32_t(f.bits / 8);
    const uint32_t align = bytes * f.channels;
    const uint64_t data = frames * align;
    std::string list;
    for (const auto& [id, text] : f.info) {
        if (id.size() != 4 || text.empty()) continue;
        list += id;
        put32(list, uint32_t(text.size() + 1));
        list += text; list.push_back('\0');
        if ((text.size() + 1) & 1) list.push_back('\0');
    }
    std::string fmt;
    put16(fmt, is_float ? 3U : 1U);
    put16(fmt, f.channels);
    put32(fmt, f.rate);
    put32(fmt, f.rate * align);
    put16(fmt, align);
    put16(fmt, bytes * 8);
    if (is_float) put16(fmt, 0);

    std::string body = "WAVE";
    const uint64_t rest = 4 + (8 + fmt.size()) + (is_float ? 12 : 0) + (list.empty() ? 0 : 12 + list.size())
                        + 8 + data + (data & 1);
    const bool rf64 = rest + 36 > 0xFFFFFFF0ULL;
    if (rf64) {
        body += "ds64"; put32(body, 28);
        put64(body, rest + 36); put64(body, data); put64(body, frames); put32(body, 0);
    }
    body += "fmt "; put32(body, uint32_t(fmt.size())); body += fmt;
    if (is_float) { body += "fact"; put32(body, 4); put32(body, rf64 ? 0xFFFFFFFFU : uint32_t(frames)); }
    if (!list.empty()) { body += "LIST"; put32(body, uint32_t(list.size() + 4)); body += "INFO"; body += list; }
    body += "data"; put32(body, rf64 ? 0xFFFFFFFFU : uint32_t(data));

    std::string head = rf64 ? "RF64" : "RIFF";
    put32(head, rf64 ? 0xFFFFFFFFU : uint32_t(rest));
    return head + body;
}

// Converts `count` float samples to the little-endian sample bytes of the format (float32 is copied as it is on a
// little-endian machine). `state` carries the dither generator from call to call; start it at any non-zero value.
inline void wav_samples(const WavFormat& f, const float* x, size_t count, std::vector<uint8_t>& out, uint32_t& state) {
    if (f.bits == 0) {
        out.resize(count * 4);
        for (size_t i = 0; i < count; ++i) {
            uint32_t raw; static_assert(sizeof(float) == 4);
            std::memcpy(&raw, x + i, 4);
            out[4 * i] = uint8_t(raw); out[4 * i + 1] = uint8_t(raw >> 8);
            out[4 * i + 2] = uint8_t(raw >> 16); out[4 * i + 3] = uint8_t(raw >> 24);
        }
        return;
    }
    const int bytes = f.bits / 8;
    const double full = std::ldexp(1.0, f.bits - 1);
    out.resize(count * size_t(bytes));
    uint8_t* o = out.data();
    for (size_t i = 0; i < count; ++i) {
        double v = double(x[i]) * full;
        if (f.bits == 16 && f.dither) {
            auto next = [&state] { state ^= state << 13; state ^= state >> 17; state ^= state << 5; return state; };
            const double a = double(next() >> 8) * (1.0 / 16777216.0);
            const double b = double(next() >> 8) * (1.0 / 16777216.0);
            v += a - b;
        }
        v = std::floor(v + 0.5);
        if (!(v >= -full)) v = -full;            // also catches NaN
        if (v > full - 1.0) v = full - 1.0;
        const uint32_t raw = uint32_t(int32_t(v));
        for (int b = 0; b < bytes; ++b) *o++ = uint8_t(raw >> (8 * b));
    }
}

} // namespace lxio
