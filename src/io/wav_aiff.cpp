// WAV (RIFF, RF64/BW64) and AIFF/AIFF-C readers of the encoder's input: integer PCM of 8 to 32 bits and 32/64-bit
// float, either byte order. A WAV whose length fields are open (written to a pipe) is read to the end of the data.

#include "io/pcm_input.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>

namespace lxio {

void check_layout(const char* format, unsigned channels, double rate) {
    if (channels != 1 && channels != 2)
        throw std::runtime_error(std::string(format) + " input: only mono and stereo are supported (the file has "
            + std::to_string(channels) + " channels)");
    if (!(rate >= 8000.0 && rate <= 384000.0))
        throw std::runtime_error(std::string(format) + " input: unsupported sample rate (8 to 384 kHz)");
}

namespace {

uint16_t le16(const uint8_t* p) { return uint16_t(p[0] | (p[1] << 8)); }
uint32_t le32(const uint8_t* p) { return uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) | (uint32_t(p[3]) << 24); }
uint64_t le64(const uint8_t* p) { return uint64_t(le32(p)) | (uint64_t(le32(p + 4)) << 32); }
uint16_t be16(const uint8_t* p) { return uint16_t((p[0] << 8) | p[1]); }
uint32_t be32(const uint8_t* p) { return (uint32_t(p[0]) << 24) | (uint32_t(p[1]) << 16) | (uint32_t(p[2]) << 8) | uint32_t(p[3]); }
bool tag(const uint8_t* p, const char* id) { return std::memcmp(p, id, 4) == 0; }

enum class Kind { unsigned_int, signed_int, floating };

// `count` samples of `bytes` bytes each -> float. Integers are left-justified in their bytes, full scale = 1.
void to_float(const uint8_t* src, size_t count, int bytes, bool big_endian, Kind kind, float* dst) {
    if (kind == Kind::floating) {
        for (size_t i = 0; i < count; ++i, src += bytes) {
            uint64_t raw = 0;
            if (big_endian) for (int b = 0; b < bytes; ++b) raw = (raw << 8) | src[b];
            else for (int b = bytes - 1; b >= 0; --b) raw = (raw << 8) | src[b];
            float v;
            if (bytes == 4) { const uint32_t r = uint32_t(raw); std::memcpy(&v, &r, 4); }
            else { double w; std::memcpy(&w, &raw, 8); v = float(w); }
            dst[i] = std::isfinite(v) ? v : 0.0f;
        }
        return;
    }
    const float scale = 1.0f / 2147483648.0f;
    if (kind == Kind::signed_int && bytes == 2 && !big_endian) {
        for (size_t i = 0; i < count; ++i, src += 2) dst[i] = float(int16_t(le16(src))) * (1.0f / 32768.0f);
        return;
    }
    if (kind == Kind::signed_int && bytes == 3 && !big_endian) {
        for (size_t i = 0; i < count; ++i, src += 3)
            dst[i] = float(int32_t((uint32_t(src[0]) << 8) | (uint32_t(src[1]) << 16) | (uint32_t(src[2]) << 24))) * scale;
        return;
    }
    for (size_t i = 0; i < count; ++i, src += bytes) {
        uint32_t raw = 0;
        if (big_endian) for (int b = 0; b < bytes; ++b) raw = (raw << 8) | src[b];
        else for (int b = bytes - 1; b >= 0; --b) raw = (raw << 8) | src[b];
        raw <<= 32 - 8 * bytes;
        if (kind == Kind::unsigned_int) raw ^= 0x80000000U;
        dst[i] = float(int32_t(raw)) * scale;
    }
}

bool valid_utf8(const std::string& s) {
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        const int extra = c < 0x80 ? 0 : (c >> 5) == 6 ? 1 : (c >> 4) == 14 ? 2 : (c >> 3) == 30 ? 3 : -1;
        if (extra < 0 || size_t(extra) > s.size() - i - 1) return false;
        for (int k = 1; k <= extra; ++k) if ((static_cast<unsigned char>(s[i + size_t(k)]) & 0xC0) != 0x80) return false;
        i += size_t(extra) + 1;
    }
    return true;
}

// Text of an INFO or AIFF text chunk: cut at the first NUL, trimmed; bytes that are not UTF-8 are read as Latin-1.
void add_tag(DecodedPcm& pcm, const char* key, const uint8_t* p, size_t n) {
    std::string text(reinterpret_cast<const char*>(p), n);
    text = text.substr(0, text.find('\0'));
    while (!text.empty() && (text.back() == ' ' || text.back() == '\r' || text.back() == '\n')) text.pop_back();
    if (text.empty()) return;
    if (!valid_utf8(text)) {
        std::string utf8;
        for (const char ch : text) {
            const unsigned char c = static_cast<unsigned char>(ch);
            if (c < 0x80) utf8.push_back(char(c));
            else { utf8.push_back(char(0xC0 | (c >> 6))); utf8.push_back(char(0x80 | (c & 0x3F))); }
        }
        text.swap(utf8);
    }
    pcm.tags.emplace_back(key, std::move(text));
}

} // namespace

DecodedPcm decode_wav(const uint8_t* d, size_t size) {
    if (size < 12 || !(tag(d, "RIFF") || tag(d, "RF64") || tag(d, "BW64")) || !tag(d + 8, "WAVE"))
        throw std::runtime_error("WAV input: not a RIFF/WAVE file");
    const uint32_t riff_size = le32(d + 4);
    DecodedPcm pcm;
    unsigned format = 0, block_align = 0, valid_bits = 0;
    bool have_format = false, have_data = false;
    uint64_t ds64_data = 0;
    const uint8_t* data = nullptr;
    uint64_t data_bytes = 0;
    size_t pos = 12;
    while (size - pos >= 8) {
        const uint8_t* id = d + pos;
        uint64_t length = le32(d + pos + 4);
        pos += 8;
        const uint64_t available = size - pos;
        if (tag(id, "data") && !have_data) {
            if (length == 0xFFFFFFFFULL) length = ds64_data ? ds64_data : available;          // RF64, or written to a pipe
            else if (length == 0 && (riff_size == 0 || riff_size == 0xFFFFFFFFU)) length = available;
            length = std::min(length, available);
            data = d + pos; data_bytes = length; have_data = true;
        } else {
            length = std::min(length, available);
            if (tag(id, "ds64") && length >= 24) ds64_data = le64(d + pos + 8);
            else if (tag(id, "fmt ") && length >= 16) {
                const uint8_t* f = d + pos;
                format = le16(f);
                pcm.channels = le16(f + 2);
                pcm.rate = le32(f + 4);
                block_align = le16(f + 12);
                pcm.bits = le16(f + 14);
                if (format == 0xFFFE && length >= 40) {       // WAVE_FORMAT_EXTENSIBLE: valid bits and the sub-format
                    valid_bits = le16(f + 18);
                    format = le16(f + 24);
                }
                have_format = true;
            } else if (tag(id, "id3 ") || tag(id, "ID3 ")) {
                if (pcm.id3.empty()) pcm.id3.assign(d + pos, d + pos + size_t(std::min(length, available)));
            } else if (tag(id, "LIST") && length >= 4 && tag(d + pos, "INFO")) {
                size_t q = pos + 4;
                const size_t end = pos + size_t(length);
                while (end - q >= 8) {
                    const uint8_t* sub = d + q;
                    const size_t n = std::min<size_t>(le32(d + q + 4), end - q - 8);
                    const uint8_t* text = d + q + 8;
                    if (tag(sub, "INAM")) add_tag(pcm, "TITLE", text, n);
                    else if (tag(sub, "IART")) add_tag(pcm, "ARTIST", text, n);
                    else if (tag(sub, "IPRD")) add_tag(pcm, "ALBUM", text, n);
                    else if (tag(sub, "ICRD")) add_tag(pcm, "DATE", text, n);
                    else if (tag(sub, "IGNR")) add_tag(pcm, "GENRE", text, n);
                    else if (tag(sub, "ITRK") || tag(sub, "IPRT")) add_tag(pcm, "TRACKNUMBER", text, n);
                    else if (tag(sub, "ICMT")) add_tag(pcm, "COMMENT", text, n);
                    else if (tag(sub, "ICOP")) add_tag(pcm, "COPYRIGHT", text, n);
                    q += 8 + n + (n & 1);
                    if (q > end) break;
                }
            }
        }
        if (length + (length & 1) >= size - pos) break;
        pos += size_t(length + (length & 1));
    }
    if (!have_format) throw std::runtime_error("WAV input: no format chunk");
    if (!have_data) throw std::runtime_error("WAV input: no audio data");
    if (format != 1 && format != 3)
        throw std::runtime_error("WAV input: only PCM and float are supported (format tag " + std::to_string(format) + ")");
    check_layout("WAV", pcm.channels, double(pcm.rate));
    int bytes = (pcm.bits + 7) / 8;
    if (block_align >= pcm.channels && block_align % pcm.channels == 0) bytes = int(block_align / pcm.channels);
    pcm.is_float = format == 3;
    if (pcm.is_float ? (bytes != 4 && bytes != 8) : (bytes < 1 || bytes > 4))
        throw std::runtime_error("WAV input: unsupported sample size (" + std::to_string(pcm.bits) + " bits)");
    if (valid_bits >= 1 && valid_bits <= unsigned(8 * bytes)) pcm.bits = uint16_t(valid_bits);
    const size_t frames = size_t(data_bytes / (uint64_t(bytes) * pcm.channels));
    pcm.interleaved.resize(frames * pcm.channels);
    to_float(data, frames * pcm.channels, bytes, false,
        pcm.is_float ? Kind::floating : bytes == 1 ? Kind::unsigned_int : Kind::signed_int, pcm.interleaved.data());
    return pcm;
}

DecodedPcm decode_aiff(const uint8_t* d, size_t size) {
    if (size < 12 || !tag(d, "FORM") || !(tag(d + 8, "AIFF") || tag(d + 8, "AIFC")))
        throw std::runtime_error("AIFF input: not an AIFF file");
    const bool aifc = tag(d + 8, "AIFC");
    DecodedPcm pcm;
    bool have_format = false, big_endian = true;
    Kind kind = Kind::signed_int;
    uint64_t frames = 0;
    double rate = 0.0;
    const uint8_t* data = nullptr;
    uint64_t data_bytes = 0;
    size_t pos = 12;
    while (size - pos >= 8) {
        const uint8_t* id = d + pos;
        const uint64_t length = std::min<uint64_t>(be32(d + pos + 4), size - pos - 8);
        pos += 8;
        const uint8_t* c = d + pos;
        if (tag(id, "COMM") && length >= 18) {
            pcm.channels = be16(c);
            frames = be32(c + 2);
            pcm.bits = be16(c + 6);
            // 80-bit extended: sign and 15-bit exponent, 64-bit mantissa with an explicit integer bit
            const int exponent = (be16(c + 8) & 0x7FFF) - 16383 - 63;
            const uint64_t mantissa = (uint64_t(be32(c + 10)) << 32) | be32(c + 14);
            rate = std::ldexp(double(mantissa), exponent);
            if (aifc && length >= 22) {
                const uint8_t* comp = c + 18;
                if (tag(comp, "NONE") || tag(comp, "twos") || tag(comp, "in24") || tag(comp, "in32")) {}
                else if (tag(comp, "sowt")) big_endian = false;
                else if (tag(comp, "raw ")) kind = Kind::unsigned_int;
                else if (tag(comp, "fl32") || tag(comp, "FL32") || tag(comp, "fl64") || tag(comp, "FL64")) kind = Kind::floating;
                else throw std::runtime_error("AIFF input: compressed AIFF-C ('"
                    + std::string(reinterpret_cast<const char*>(comp), 4) + "') is not supported");
            }
            have_format = true;
        } else if (tag(id, "SSND") && length >= 8 && !data) {
            const uint64_t offset = std::min<uint64_t>(be32(c), length - 8);
            data = c + 8 + offset;
            data_bytes = length - 8 - offset;
        } else if (tag(id, "ID3 ") || tag(id, "id3 ")) {
            if (pcm.id3.empty()) pcm.id3.assign(c, c + size_t(length));
        } else if (tag(id, "NAME")) add_tag(pcm, "TITLE", c, size_t(length));
        else if (tag(id, "AUTH")) add_tag(pcm, "ARTIST", c, size_t(length));
        else if (tag(id, "(c) ")) add_tag(pcm, "COPYRIGHT", c, size_t(length));
        else if (tag(id, "ANNO")) add_tag(pcm, "COMMENT", c, size_t(length));
        if (length + (length & 1) >= size - pos) break;
        pos += size_t(length + (length & 1));
    }
    if (!have_format) throw std::runtime_error("AIFF input: no format chunk");
    if (!data) throw std::runtime_error("AIFF input: no audio data");
    check_layout("AIFF", pcm.channels, rate);
    pcm.rate = uint32_t(std::lround(rate));
    pcm.is_float = kind == Kind::floating;
    const int bytes = (pcm.bits + 7) / 8;
    if (pcm.is_float ? (bytes != 4 && bytes != 8) : (bytes < 1 || bytes > 4))
        throw std::runtime_error("AIFF input: unsupported sample size (" + std::to_string(pcm.bits) + " bits)");
    const uint64_t stored = data_bytes / (uint64_t(bytes) * pcm.channels);
    frames = frames ? std::min(frames, stored) : stored;
    pcm.interleaved.resize(size_t(frames) * pcm.channels);
    to_float(data, size_t(frames) * pcm.channels, bytes, big_endian, kind, pcm.interleaved.data());
    return pcm;
}

} // namespace lxio
