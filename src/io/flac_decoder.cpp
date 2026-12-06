// FLAC decoder of the encoder's input (RFC 9639): every subframe type, all stereo decorrelations, wasted bits,
// both Rice codings with escape partitions, 4 to 32 bits per sample, fixed and variable block size. The header
// CRC-8 and the CRC-16 of every frame are checked, so a damaged file is refused instead of encoded.
// Plain C++20, no library and no operating-system decoder: the same input works on every platform.

#include "io/pcm_input.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <type_traits>

#if defined(_MSC_VER) && !defined(__clang__)
#include <cstdlib>
#endif

namespace lxio {
namespace {

[[noreturn]] void bad(const char* what) { throw std::runtime_error(std::string("FLAC input: ") + what); }

struct CrcTables {
    uint8_t c8[256];
    uint16_t c16[8][256];      // slicing by 8: c16[t][i] = CRC of byte i followed by t zero bytes
    CrcTables() {
        for (unsigned i = 0; i < 256; ++i) {
            unsigned a = i;
            for (int k = 0; k < 8; ++k) a = (a & 0x80U) ? ((a << 1) ^ 0x07U) : (a << 1);
            c8[i] = uint8_t(a);
            unsigned b = i << 8;
            for (int k = 0; k < 8; ++k) b = (b & 0x8000U) ? ((b << 1) ^ 0x8005U) : (b << 1);
            c16[0][i] = uint16_t(b);
        }
        for (int t = 1; t < 8; ++t)
            for (unsigned i = 0; i < 256; ++i) {
                const unsigned x = c16[t - 1][i];
                c16[t][i] = uint16_t((x << 8) ^ c16[0][x >> 8]);
            }
    }
};
const CrcTables& crc_tables() { static const CrcTables tables; return tables; }

uint8_t crc8(const uint8_t* p, size_t n) {
    const uint8_t* t = crc_tables().c8;
    uint8_t c = 0;
    while (n--) c = t[c ^ *p++];
    return c;
}

uint16_t crc16(const uint8_t* p, size_t n) {
    const auto& t = crc_tables().c16;
    unsigned c = 0;
    while (n >= 8) {
        c ^= (unsigned(p[0]) << 8) | p[1];
        c = unsigned(t[7][c >> 8]) ^ t[6][c & 0xFFU] ^ t[5][p[2]] ^ t[4][p[3]]
          ^ t[3][p[4]] ^ t[2][p[5]] ^ t[1][p[6]] ^ t[0][p[7]];
        p += 8; n -= 8;
    }
    while (n--) c = ((c << 8) & 0xFFFFU) ^ t[0][((c >> 8) ^ *p++) & 0xFFU];
    return uint16_t(c);
}

inline uint64_t load_be64(const uint8_t* p) {
    uint64_t v;
    std::memcpy(&v, p, 8);
    if constexpr (std::endian::native == std::endian::little) {
#if defined(_MSC_VER) && !defined(__clang__)
        v = _byteswap_uint64(v);
#else
        v = __builtin_bswap64(v);
#endif
    }
    return v;
}

// MSB-first bit reader. `left` bits at the top of `buf` are valid; whatever lies below them is either zero or a
// copy of the bits that the next refill puts there, so a refill may OR over it.
class Bits {
public:
    Bits(const uint8_t* begin, const uint8_t* end) : p_(begin), end_(end) {}

    inline void refill() {
        if (end_ - p_ >= 8) {
            buf_ |= load_be64(p_) >> left_;
            p_ += (63 - left_) >> 3;
            left_ |= 56;
        } else {
            while (left_ <= 56) {
                uint64_t byte = 0;
                if (p_ < end_) byte = *p_++;
                else if (++over_ > 64) bad("file ends inside a frame");
                buf_ |= byte << (56 - left_);
                left_ += 8;
            }
        }
    }
    // 0..32 bits
    inline uint32_t read(int bits) {
        if (bits == 0) return 0;
        if (left_ < bits) refill();
        const uint32_t v = uint32_t(buf_ >> (64 - bits));
        buf_ <<= bits; left_ -= bits;
        return v;
    }
    // 1..33 bits, two's complement
    inline int64_t read_signed(int bits) {
        uint64_t v;
        if (bits > 32) { v = uint64_t(read(bits - 32)) << 32; v |= read(32); }
        else v = read(bits);
        return int64_t(v << (64 - bits)) >> (64 - bits);
    }
    // number of zero bits before the next one bit; the one bit is consumed
    inline uint32_t unary() {
        uint32_t q = 0;
        for (;;) {
            const int zeros = buf_ ? std::countl_zero(buf_) : 64;
            if (zeros < left_) {
                buf_ <<= zeros; buf_ <<= 1; left_ -= zeros + 1;
                return q + uint32_t(zeros);
            }
            q += uint32_t(left_);
            buf_ = 0; left_ = 0;
            refill();
        }
    }
    // One Rice code with parameter k (0..30): unary quotient, k low bits, zigzag sign.
    inline int64_t rice(int k) {
        if (left_ < 48) refill();
        const int zeros = buf_ ? std::countl_zero(buf_) : 64;
        uint64_t v;
        if (zeros + 1 + k <= left_) {                       // the whole code is in the buffer (nearly always)
            const uint64_t rest = buf_ << zeros << 1;
            v = (uint64_t(zeros) << k) | ((rest >> 1) >> (63 - k));
            buf_ = rest << k; left_ -= zeros + 1 + k;
        } else {
            const uint64_t q = unary();
            v = (q << k) | read(k);
        }
        return int64_t(v >> 1) ^ -int64_t(v & 1);
    }
    inline void align() { const int k = left_ & 7; buf_ <<= k; left_ -= k; }
    // After align(): the byte after the last bit read. Near the end of the file a refill takes zero bytes from
    // behind it (counted in over_); they only matter if bits of them were consumed.
    bool overrun() const noexcept { return over_ > unsigned(left_ >> 3); }
    const uint8_t* position() const noexcept { return p_ + over_ - (left_ >> 3); }

private:
    const uint8_t* p_;
    const uint8_t* end_;
    uint64_t buf_ = 0;
    int left_ = 0;
    unsigned over_ = 0;
};

struct StreamInfo {
    uint32_t rate = 0;
    int channels = 0;
    int bps = 0;
    uint64_t total = 0;       // samples per channel, 0 = unknown
};

struct Frame {
    uint32_t blocksize = 0;
    uint32_t rate = 0;
    int assignment = 0;       // 0 independent, 1 left/side, 2 side/right, 3 mid/side
    int channels = 0;
    int bps = 0;
    size_t header_bytes = 0;
};

// False if `d` does not start with a well-formed frame header (sync, reserved bits, CRC-8).
bool parse_frame_header(const uint8_t* d, size_t avail, const StreamInfo& info, Frame& f) {
    if (avail < 6) return false;
    if (d[0] != 0xFF || (d[1] & 0xFE) != 0xF8) return false;
    const int bs_code = d[2] >> 4, sr_code = d[2] & 15, ch_code = d[3] >> 4, ss_code = (d[3] >> 1) & 7;
    if ((d[3] & 1) != 0 || bs_code == 0 || sr_code == 15 || ch_code > 10 || ss_code == 3) return false;
    size_t pos = 4;
    const uint8_t lead = d[pos];
    int extra;
    if (lead < 0x80) extra = 0;
    else if (lead < 0xC0) return false;
    else if (lead < 0xE0) extra = 1;
    else if (lead < 0xF0) extra = 2;
    else if (lead < 0xF8) extra = 3;
    else if (lead < 0xFC) extra = 4;
    else if (lead < 0xFE) extra = 5;
    else if (lead == 0xFE) extra = 6;
    else return false;
    if (pos + 1 + size_t(extra) + 5 > avail) return false;   // room for the optional fields and the CRC
    for (int k = 1; k <= extra; ++k) if ((d[pos + size_t(k)] & 0xC0) != 0x80) return false;
    pos += 1 + size_t(extra);

    switch (bs_code) {
        case 1: f.blocksize = 192; break;
        case 2: case 3: case 4: case 5: f.blocksize = 576U << (bs_code - 2); break;
        case 6: f.blocksize = uint32_t(d[pos]) + 1; pos += 1; break;
        case 7: f.blocksize = ((uint32_t(d[pos]) << 8) | d[pos + 1]) + 1; pos += 2; break;
        default: f.blocksize = 256U << (bs_code - 8); break;
    }
    static const uint32_t rates[12] = { 0, 88200, 176400, 192000, 8000, 16000, 22050, 24000, 32000, 44100, 48000, 96000 };
    if (sr_code < 12) f.rate = sr_code ? rates[sr_code] : info.rate;
    else if (sr_code == 12) { f.rate = uint32_t(d[pos]) * 1000U; pos += 1; }
    else {
        f.rate = (uint32_t(d[pos]) << 8) | d[pos + 1]; pos += 2;
        if (sr_code == 14) f.rate *= 10U;
    }
    if (crc8(d, pos) != d[pos]) return false;
    f.header_bytes = pos + 1;
    f.channels = ch_code < 8 ? ch_code + 1 : 2;
    f.assignment = ch_code < 8 ? 0 : ch_code - 7;
    static const int sizes[8] = { 0, 8, 12, 0, 16, 20, 24, 32 };
    f.bps = ss_code ? sizes[ss_code] : info.bps;
    return true;
}

bool matches(const Frame& f, const StreamInfo& info) {
    return f.channels == info.channels && f.bps == info.bps && f.rate == info.rate;
}

template<class S>
void read_residual(Bits& br, S* out, int blocksize, int order) {
    const int method = int(br.read(2));
    if (method > 1) bad("reserved residual coding");
    const int param_bits = method ? 5 : 4;
    const int escape = (1 << param_bits) - 1;
    const int partition_order = int(br.read(4));
    const int per = blocksize >> partition_order;
    if ((per << partition_order) != blocksize && partition_order != 0) bad("block size does not fit its partitions");
    if (per < order) bad("partition shorter than the predictor");
    int i = order;
    for (int part = 0; part < (1 << partition_order); ++part) {
        const int count = per - (part == 0 ? order : 0);
        const int k = int(br.read(param_bits));
        if (k == escape) {
            const int raw_bits = int(br.read(5));
            for (int t = 0; t < count; ++t) out[i++] = raw_bits ? S(br.read_signed(raw_bits)) : S(0);
        } else {
            for (int t = 0; t < count; ++t) out[i++] = S(br.rice(k));
        }
    }
}

template<class S>
void fixed_restore(S* s, int n, int order) {
    using U = std::make_unsigned_t<S>;     // wrapping arithmetic: the true results fit, intermediates need not
    switch (order) {
        case 1: for (int i = 1; i < n; ++i) s[i] = S(U(s[i]) + U(s[i - 1])); break;
        case 2: for (int i = 2; i < n; ++i) s[i] = S(U(s[i]) + 2 * U(s[i - 1]) - U(s[i - 2])); break;
        case 3: for (int i = 3; i < n; ++i) s[i] = S(U(s[i]) + 3 * U(s[i - 1]) - 3 * U(s[i - 2]) + U(s[i - 3])); break;
        case 4: for (int i = 4; i < n; ++i)
                    s[i] = S(U(s[i]) + 4 * U(s[i - 1]) - 6 * U(s[i - 2]) + 4 * U(s[i - 3]) - U(s[i - 4]));
                break;
        default: break;
    }
}

// LPC synthesis with the order N known at compile time, so that the sum is unrolled. c[j] multiplies the sample
// j + 1 places back. A = uint32_t when the largest possible sum of products fits 32 bits, else uint64_t.
template<class S, class A, int N>
void lpc_order(S* s, int n, const int32_t* c, int shift) {
    using U = std::make_unsigned_t<S>;
    using I = std::make_signed_t<A>;
    A k[N];
    for (int j = 0; j < N; ++j) k[j] = A(I(c[j]));
    // The newest sample is kept in a register and its product is added last: the loop-carried chain is then one
    // multiply and two adds instead of a pass through memory and N adds.
    A newest = A(I(s[N - 1]));
    for (int i = N; i < n; ++i) {
        A sum = 0;
        for (int j = N - 1; j >= 1; --j) sum += k[j] * A(I(s[i - 1 - j]));
        sum += k[0] * newest;
        const S value = S(U(s[i]) + U(I(sum) >> shift));
        s[i] = value;
        newest = A(I(value));
    }
}

template<class S, class A>
void lpc_dispatch(S* s, int n, int order, const int32_t* c, int shift) {
    switch (order) {
#define LX_LPC(N) case N: lpc_order<S, A, N>(s, n, c, shift); break;
        LX_LPC(1) LX_LPC(2) LX_LPC(3) LX_LPC(4) LX_LPC(5) LX_LPC(6) LX_LPC(7) LX_LPC(8)
        LX_LPC(9) LX_LPC(10) LX_LPC(11) LX_LPC(12) LX_LPC(13) LX_LPC(14) LX_LPC(15) LX_LPC(16)
        LX_LPC(17) LX_LPC(18) LX_LPC(19) LX_LPC(20) LX_LPC(21) LX_LPC(22) LX_LPC(23) LX_LPC(24)
        LX_LPC(25) LX_LPC(26) LX_LPC(27) LX_LPC(28) LX_LPC(29) LX_LPC(30) LX_LPC(31) LX_LPC(32)
#undef LX_LPC
        default: break;
    }
}

template<class S>
void lpc_restore(S* s, int n, int order, const int32_t* c, int shift, bool wide) {
    if (!wide && sizeof(S) == 4) lpc_dispatch<S, uint32_t>(s, n, order, c, shift);
    else lpc_dispatch<S, uint64_t>(s, n, order, c, shift);
}

template<class S>
void read_subframe(Bits& br, S* s, int n, int bps) {
    using U = std::make_unsigned_t<S>;
    if (br.read(1)) bad("damaged subframe header");
    const int type = int(br.read(6));
    int wasted = 0;
    if (br.read(1)) {
        wasted = int(br.unary()) + 1;
        if (wasted >= bps) bad("damaged subframe header");
        bps -= wasted;
    }
    if (type == 0) {
        const S v = S(br.read_signed(bps));
        for (int i = 0; i < n; ++i) s[i] = v;
    } else if (type == 1) {
        for (int i = 0; i < n; ++i) s[i] = S(br.read_signed(bps));
    } else if (type >= 8 && type <= 12) {
        const int order = type - 8;
        if (order > n) bad("predictor longer than the block");
        for (int i = 0; i < order; ++i) s[i] = S(br.read_signed(bps));
        read_residual(br, s, n, order);
        fixed_restore(s, n, order);
    } else if (type >= 32) {
        const int order = type - 31;
        if (order > n) bad("predictor longer than the block");
        for (int i = 0; i < order; ++i) s[i] = S(br.read_signed(bps));
        const int precision = int(br.read(4)) + 1;
        if (precision == 16) bad("reserved predictor precision");
        const int shift = int(br.read_signed(5));
        if (shift < 0) bad("negative predictor shift");
        int32_t coef[32];
        for (int j = 0; j < order; ++j) coef[j] = int32_t(br.read_signed(precision));
        read_residual(br, s, n, order);
        // 32-bit arithmetic is exact if the largest possible sum of products fits; samples have `bps` bits.
        uint64_t weight = 0;
        for (int j = 0; j < order; ++j) weight += uint64_t(coef[j] < 0 ? -int64_t(coef[j]) : int64_t(coef[j]));
        lpc_restore(s, n, order, coef, shift, (weight << (bps - 1)) > 0x7FFFFFFFULL);
    } else {
        bad("reserved subframe type");
    }
    if (wasted) for (int i = 0; i < n; ++i) s[i] = S(U(s[i]) << wasted);
}

template<class S>
void decode_frames(const uint8_t* d, size_t size, size_t pos, const StreamInfo& info, std::vector<float>& out) {
    const int nch = info.channels;
    std::vector<S> work(size_t(nch) * 65536);
    const float scale = std::ldexp(1.0f, -(info.bps - 1));
    uint64_t done = 0;
    Frame f;
    while (pos < size && (info.total == 0 || done < info.total)) {
        if (!parse_frame_header(d + pos, size - pos, info, f)) {
            // Not a frame: tags appended to the file end the audio; a frame further on means lost data.
            for (size_t q = pos + 1; q + 6 <= size; ++q)
                if (d[q] == 0xFF && parse_frame_header(d + q, size - q, info, f) && matches(f, info))
                    bad("damaged data between two frames");
            break;
        }
        if (!matches(f, info)) bad("sample rate, channel count or sample size changes inside the file");
        const int n = int(f.blocksize);
        Bits br(d + pos + f.header_bytes, d + size);
        for (int c = 0; c < nch; ++c) {
            const bool side = (f.assignment == 1 && c == 1) || (f.assignment == 2 && c == 0) || (f.assignment == 3 && c == 1);
            read_subframe(br, work.data() + size_t(c) * 65536, n, f.bps + (side ? 1 : 0));
        }
        br.align();
        if (br.overrun()) bad("file ends inside a frame");
        const uint8_t* frame_end = br.position();
        if (size_t(d + size - frame_end) < 2) bad("file ends inside a frame");
        if (crc16(d + pos, size_t(frame_end - (d + pos))) != ((unsigned(frame_end[0]) << 8) | frame_end[1]))
            bad("frame checksum mismatch (the file is damaged)");
        pos = size_t(frame_end - d) + 2;

        const size_t old = out.size();
        out.resize(old + size_t(n) * size_t(nch));
        float* o = out.data() + old;
        if (nch == 2) {
            S* a = work.data();
            S* b = work.data() + 65536;
            if (f.assignment == 1) {            // left, side
                for (int i = 0; i < n; ++i) b[i] = S(int64_t(a[i]) - int64_t(b[i]));
            } else if (f.assignment == 2) {     // side, right
                for (int i = 0; i < n; ++i) a[i] = S(int64_t(a[i]) + int64_t(b[i]));
            } else if (f.assignment == 3) {     // mid, side
                for (int i = 0; i < n; ++i) {
                    const int64_t sd = int64_t(b[i]);
                    const int64_t md = int64_t(uint64_t(int64_t(a[i])) << 1) | (sd & 1);
                    a[i] = S((md + sd) >> 1);
                    b[i] = S((md - sd) >> 1);
                }
            }
            for (int i = 0; i < n; ++i) { o[2 * i] = float(a[i]) * scale; o[2 * i + 1] = float(b[i]) * scale; }
        } else {
            for (int c = 0; c < nch; ++c) {
                const S* a = work.data() + size_t(c) * 65536;
                for (int i = 0; i < n; ++i) o[size_t(i) * size_t(nch) + size_t(c)] = float(a[i]) * scale;
            }
        }
        done += uint64_t(n);
    }
    if (info.total) {
        if (done < info.total) bad("the file is shorter than its header says (truncated)");
        out.resize(size_t(info.total) * size_t(nch));
    }
}

} // namespace

DecodedPcm decode_flac(const uint8_t* d, size_t size) {
    if (size < 8 || std::memcmp(d, "fLaC", 4) != 0) bad("not a native FLAC stream");
    size_t pos = 4;
    StreamInfo info;
    bool have_info = false;
    for (bool last = false; !last;) {
        if (size - pos < 4) bad("truncated metadata");
        last = (d[pos] & 0x80) != 0;
        const int type = d[pos] & 0x7F;
        const size_t length = (size_t(d[pos + 1]) << 16) | (size_t(d[pos + 2]) << 8) | d[pos + 3];
        pos += 4;
        if (length > size - pos) bad("truncated metadata");
        if (type == 0) {
            if (length < 34) bad("damaged STREAMINFO block");
            const uint8_t* b = d + pos;
            info.rate = (uint32_t(b[10]) << 12) | (uint32_t(b[11]) << 4) | (b[12] >> 4);
            info.channels = ((b[12] >> 1) & 7) + 1;
            info.bps = (((b[12] & 1) << 4) | (b[13] >> 4)) + 1;
            info.total = (uint64_t(b[13] & 15) << 32) | (uint64_t(b[14]) << 24) | (uint64_t(b[15]) << 16)
                       | (uint64_t(b[16]) << 8) | b[17];
            have_info = true;
        }
        pos += length;
    }
    if (!have_info) bad("no STREAMINFO block");
    if (info.bps < 4) bad("unsupported sample size");
    check_layout("FLAC", unsigned(info.channels), double(info.rate));

    DecodedPcm pcm;
    pcm.rate = info.rate;
    pcm.channels = uint16_t(info.channels);
    pcm.bits = uint16_t(info.bps);
    if (info.total) {
        if (info.total > (uint64_t(1) << 36)) bad("damaged STREAMINFO block");
        // the header is not trusted with more memory than the file could plausibly fill
        pcm.interleaved.reserve(size_t(std::min<uint64_t>(info.total * uint64_t(info.channels), uint64_t(size) * 16)));
    }
    // The side channel of a stereo pair is one bit wider than the file's samples.
    if (info.bps < 32) decode_frames<int32_t>(d, size, pos, info, pcm.interleaved);
    else decode_frames<int64_t>(d, size, pos, info, pcm.interleaved);
    return pcm;
}

} // namespace lxio
