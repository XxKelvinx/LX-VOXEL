// PNG and BMP to pixels, for cover pictures that are coded as JPEG XL. Own code: an inflate (RFC 1951) in the style
// of zlib's "puff", the PNG filters and Adam7, palettes and tRNS; BMP with palettes, 24 and 32 bit.
#include "container/cover.hpp"

#include <algorithm>
#include <cstdlib>
#include <cstring>

namespace lxvoxel::container::img {
namespace {

uint32_t be32(const uint8_t* p) { return (uint32_t(p[0]) << 24) | (uint32_t(p[1]) << 16) | (uint32_t(p[2]) << 8) | p[3]; }
uint32_t le32(const uint8_t* p) { return uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) | (uint32_t(p[3]) << 24); }
uint16_t le16(const uint8_t* p) { return uint16_t(p[0] | (p[1] << 8)); }

constexpr uint64_t MAX_PIXELS = uint64_t(1) << 27;   // 134 megapixels: far beyond any cover

// ---------------------------------------------------------------- inflate
struct BitIn {
    const uint8_t* p; size_t n; size_t pos = 0; uint32_t buf = 0; int cnt = 0; bool ok = true;
    uint32_t bits(int k) {
        while (cnt < k) {
            if (pos >= n) { ok = false; return 0; }
            buf |= uint32_t(p[pos++]) << cnt; cnt += 8;
        }
        const uint32_t v = buf & ((1u << k) - 1u);
        buf >>= k; cnt -= k;
        return v;
    }
};
struct Huff { uint16_t count[16]; uint16_t sym[320]; };

// Canonical code from code lengths. False if over-subscribed (an incomplete code is allowed).
bool build(Huff& h, const uint8_t* len, int n) {
    std::memset(h.count, 0, sizeof h.count);
    for (int s = 0; s < n; ++s) ++h.count[len[s]];
    if (h.count[0] == n) return true;
    int left = 1;
    for (int l = 1; l < 16; ++l) { left <<= 1; left -= h.count[l]; if (left < 0) return false; }
    uint16_t offs[16]; offs[1] = 0;
    for (int l = 1; l < 15; ++l) offs[l + 1] = uint16_t(offs[l] + h.count[l]);
    for (int s = 0; s < n; ++s) if (len[s]) h.sym[offs[len[s]]++] = uint16_t(s);
    return true;
}
int decode_sym(BitIn& in, const Huff& h) {
    int code = 0, first = 0, index = 0;
    for (int l = 1; l < 16; ++l) {
        code |= int(in.bits(1));
        const int count = h.count[l];
        if (code - count < first) return h.sym[index + (code - first)];
        index += count; first += count; first <<= 1; code <<= 1;
        if (!in.ok) return -1;
    }
    return -1;
}

const uint16_t LBASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
const uint8_t LEXT[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
const uint16_t DBASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073,
                            4097, 6145, 8193, 12289, 16385, 24577};
const uint8_t DEXT[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

bool codes(BitIn& in, const Huff& lit, const Huff& dist, std::vector<uint8_t>& out, size_t limit) {
    for (;;) {
        int s = decode_sym(in, lit);
        if (s < 0 || !in.ok) return false;
        if (s < 256) { if (out.size() >= limit) return false; out.push_back(uint8_t(s)); continue; }
        if (s == 256) return true;
        s -= 257;
        if (s >= 29) return false;
        const size_t len = LBASE[s] + in.bits(LEXT[s]);
        const int d = decode_sym(in, dist);
        if (d < 0 || d >= 30) return false;
        const size_t back = DBASE[d] + in.bits(DEXT[d]);
        if (!in.ok || back > out.size() || out.size() + len > limit) return false;
        const size_t from = out.size() - back;
        for (size_t k = 0; k < len; ++k) out.push_back(out[from + k]);
    }
}

bool inflate_raw(BitIn& in, std::vector<uint8_t>& out, size_t limit) {
    for (;;) {
        const uint32_t last = in.bits(1), type = in.bits(2);
        if (!in.ok) return false;
        if (type == 0) {
            in.buf = 0; in.cnt = 0;   // to the byte boundary
            const uint32_t len = in.bits(16), nlen = in.bits(16);
            if (!in.ok || (len ^ 0xFFFFu) != nlen || in.pos + len > in.n || out.size() + len > limit) return false;
            out.insert(out.end(), in.p + in.pos, in.p + in.pos + len);
            in.pos += len;
        } else if (type == 1) {
            static Huff lit, dist; static bool made = false;
            if (!made) {
                uint8_t l[288];
                for (int s = 0; s < 288; ++s) l[s] = s < 144 ? 8 : s < 256 ? 9 : s < 280 ? 7 : 8;
                build(lit, l, 288);
                uint8_t d[30]; std::memset(d, 5, sizeof d); build(dist, d, 30);
                made = true;
            }
            if (!codes(in, lit, dist, out, limit)) return false;
        } else if (type == 2) {
            const int nlen = int(in.bits(5)) + 257, ndist = int(in.bits(5)) + 1, ncode = int(in.bits(4)) + 4;
            if (!in.ok || nlen > 286 || ndist > 30) return false;
            static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
            uint8_t lens[320] = {};
            for (int k = 0; k < ncode; ++k) lens[order[k]] = uint8_t(in.bits(3));
            Huff lencode;
            if (!build(lencode, lens, 19)) return false;
            std::memset(lens, 0, sizeof lens);
            int idx = 0;
            while (idx < nlen + ndist) {
                const int s = decode_sym(in, lencode);
                if (s < 0 || !in.ok) return false;
                if (s < 16) { lens[idx++] = uint8_t(s); continue; }
                uint8_t v = 0; int rep;
                if (s == 16) { if (idx == 0) return false; v = lens[idx - 1]; rep = 3 + int(in.bits(2)); }
                else if (s == 17) rep = 3 + int(in.bits(3));
                else rep = 11 + int(in.bits(7));
                if (idx + rep > nlen + ndist) return false;
                while (rep--) lens[idx++] = v;
            }
            if (lens[256] == 0) return false;
            Huff lit, dist;
            if (!build(lit, lens, nlen) || !build(dist, lens + nlen, ndist)) return false;
            if (!codes(in, lit, dist, out, limit)) return false;
        } else return false;
        if (last) return true;
    }
}

} // namespace

bool inflate_zlib(const uint8_t* p, size_t n, std::vector<uint8_t>& out, size_t limit) {
    out.clear();
    if (n < 2 || (p[0] & 0x0F) != 8 || ((p[0] << 8) | p[1]) % 31 != 0 || (p[1] & 0x20)) return false;
    BitIn in{p + 2, n - 2};
    return inflate_raw(in, out, limit);   // the Adler-32 at the end is not checked
}

// ---------------------------------------------------------------- PNG
bool decode_png(const uint8_t* p, size_t n, Pixels& out, std::string& err) {
    out = Pixels{};
    if (detect(p, n) != SRC_PNG) { err = "not a PNG"; return false; }
    uint32_t w = 0, h = 0; int depth = 0, ct = -1, interlace = 0;
    std::vector<uint8_t> idat, plte, trns;
    bool ihdr = false, end = false;
    for (size_t pos = 8; pos + 12 <= n && !end;) {
        const uint32_t len = be32(p + pos);
        const uint8_t* type = p + pos + 4;
        const uint8_t* d = p + pos + 8;
        if (len > n - pos - 12) { err = "PNG is truncated"; return false; }
        if (!std::memcmp(type, "IHDR", 4)) {
            if (len < 13) { err = "bad PNG header"; return false; }
            w = be32(d); h = be32(d + 4); depth = d[8]; ct = d[9]; interlace = d[12];
            if (d[10] != 0 || d[11] != 0 || interlace > 1) { err = "unsupported PNG compression, filter or interlace method"; return false; }
            ihdr = true;
        } else if (!std::memcmp(type, "PLTE", 4)) plte.assign(d, d + len);
        else if (!std::memcmp(type, "tRNS", 4)) trns.assign(d, d + len);
        else if (!std::memcmp(type, "iCCP", 4)) {
            size_t k = 0; while (k < len && d[k]) ++k;
            if (k + 2 < len && d[k + 1] == 0) {
                std::vector<uint8_t> icc;
                if (inflate_zlib(d + k + 2, len - k - 2, icc, 16u << 20)) out.icc = std::move(icc);
            }
        } else if (!std::memcmp(type, "IDAT", 4)) idat.insert(idat.end(), d, d + len);
        else if (!std::memcmp(type, "IEND", 4)) end = true;
        else if (!std::memcmp(type, "acTL", 4)) {}   // APNG: only the default image is used
        pos += 12 + size_t(len);
    }
    if (!ihdr || idat.empty()) { err = "PNG has no image data"; return false; }
    const bool ok_depth =
        (ct == 0 && (depth == 1 || depth == 2 || depth == 4 || depth == 8 || depth == 16)) ||
        (ct == 3 && (depth == 1 || depth == 2 || depth == 4 || depth == 8)) ||
        ((ct == 2 || ct == 4 || ct == 6) && (depth == 8 || depth == 16));
    if (!ok_depth) { err = "bad PNG colour type or bit depth"; return false; }
    if (!w || !h || uint64_t(w) * h > MAX_PIXELS) { err = "PNG size out of range"; return false; }
    if (ct == 3 && (plte.size() < 3 || plte.size() % 3)) { err = "PNG palette missing"; return false; }

    const int sch = ct == 0 ? 1 : ct == 2 ? 3 : ct == 3 ? 1 : ct == 4 ? 2 : 4;   // samples per pixel in the file
    const int bpp_bits = sch * depth;
    const size_t bpp = size_t(std::max(1, bpp_bits / 8));
    const bool has_trns = !trns.empty() && (ct == 0 || ct == 2 || ct == 3);
    out.width = w; out.height = h;
    out.bits = depth == 16 ? 16 : 8;
    out.channels = (ct == 0 ? 1 : ct == 4 ? 2 : ct == 6 ? 4 : 3) + ((has_trns && (ct == 0 || ct == 2 || ct == 3)) ? 1 : 0);
    if (ct == 4 || ct == 6) out.channels = sch;
    const size_t obytes = size_t(out.bits / 8);
    out.data.assign(size_t(w) * h * size_t(out.channels) * obytes, 0);

    // passes: (x0, y0, dx, dy)
    static const int adam7[7][4] = {{0, 0, 8, 8}, {4, 0, 8, 8}, {0, 4, 4, 8}, {2, 0, 4, 4}, {0, 2, 2, 4}, {1, 0, 2, 2}, {0, 1, 1, 2}};
    static const int single[1][4] = {{0, 0, 1, 1}};
    const int (*passes)[4] = interlace ? adam7 : single;
    const int npass = interlace ? 7 : 1;
    uint64_t need = 0;
    for (int k = 0; k < npass; ++k) {
        const uint64_t pw = (uint64_t(w) + uint64_t(passes[k][2] - passes[k][0] - 1)) / uint64_t(passes[k][2]);
        const uint64_t ph = (uint64_t(h) + uint64_t(passes[k][3] - passes[k][1] - 1)) / uint64_t(passes[k][3]);
        if (pw && ph) need += ph * ((pw * uint64_t(bpp_bits) + 7) / 8 + 1);
    }
    std::vector<uint8_t> raw;
    if (!inflate_zlib(idat.data(), idat.size(), raw, size_t(need)) || raw.size() < need) { err = "PNG image data is damaged"; return false; }

    const uint32_t trns_gray = (ct == 0 && trns.size() >= 2) ? (uint32_t(trns[0]) << 8 | trns[1]) : 0xFFFFFFFFu;
    const uint32_t tr = (ct == 2 && trns.size() >= 6) ? (uint32_t(trns[0]) << 8 | trns[1]) : 0xFFFFFFFFu;
    const uint32_t tg = (ct == 2 && trns.size() >= 6) ? (uint32_t(trns[2]) << 8 | trns[3]) : 0;
    const uint32_t tb = (ct == 2 && trns.size() >= 6) ? (uint32_t(trns[4]) << 8 | trns[5]) : 0;
    const uint32_t maxv = (1u << depth) - 1u;

    size_t at = 0;
    std::vector<uint8_t> prev, cur;
    for (int k = 0; k < npass; ++k) {
        const uint32_t x0 = uint32_t(passes[k][0]), y0 = uint32_t(passes[k][1]), dx = uint32_t(passes[k][2]), dy = uint32_t(passes[k][3]);
        if (x0 >= w || y0 >= h) continue;
        const uint32_t pw = (w - x0 + dx - 1) / dx, ph = (h - y0 + dy - 1) / dy;
        const size_t rb = (size_t(pw) * size_t(bpp_bits) + 7) / 8;
        prev.assign(rb, 0); cur.assign(rb, 0);
        for (uint32_t y = 0; y < ph; ++y) {
            const uint8_t f = raw[at++];
            const uint8_t* s = &raw[at]; at += rb;
            for (size_t i = 0; i < rb; ++i) {
                const int a = i >= bpp ? cur[i - bpp] : 0, b = prev[i], c = i >= bpp ? prev[i - bpp] : 0;
                int v = s[i];
                switch (f) {
                    case 0: break;
                    case 1: v += a; break;
                    case 2: v += b; break;
                    case 3: v += (a + b) / 2; break;
                    case 4: {
                        const int pp = a + b - c, pa = std::abs(pp - a), pb = std::abs(pp - b), pc = std::abs(pp - c);
                        v += (pa <= pb && pa <= pc) ? a : (pb <= pc ? b : c);
                        break;
                    }
                    default: err = "bad PNG filter"; return false;
                }
                cur[i] = uint8_t(v);
            }
            const uint32_t oy = y0 + y * dy;
            for (uint32_t x = 0; x < pw; ++x) {
                const uint32_t ox = x0 + x * dx;
                uint8_t* o = &out.data[(size_t(oy) * w + ox) * size_t(out.channels) * obytes];
                auto sample = [&](int i) -> uint32_t {   // sample i of pixel x at the file's depth
                    if (depth == 16) { const size_t q = (size_t(x) * size_t(sch) + size_t(i)) * 2; return uint32_t(cur[q]) << 8 | cur[q + 1]; }
                    if (depth == 8) return cur[size_t(x) * size_t(sch) + size_t(i)];
                    const size_t bit = size_t(x) * size_t(depth);
                    return (uint32_t(cur[bit >> 3]) >> (8 - depth - int(bit & 7))) & maxv;
                };
                auto put = [&](int c, uint32_t v) {   // v at the output depth
                    if (obytes == 2) { o[2 * c] = uint8_t(v >> 8); o[2 * c + 1] = uint8_t(v); } else o[c] = uint8_t(v);
                };
                if (ct == 3) {
                    const uint32_t i = sample(0);
                    if (size_t(i) * 3 + 2 >= plte.size()) { err = "PNG palette index out of range"; return false; }
                    put(0, plte[3 * i]); put(1, plte[3 * i + 1]); put(2, plte[3 * i + 2]);
                    if (out.channels == 4) put(3, i < trns.size() ? trns[i] : 255u);
                } else if (ct == 0) {
                    const uint32_t v = sample(0);
                    put(0, depth >= 8 ? v : v * 255u / maxv);
                    if (out.channels == 2) put(1, v == trns_gray ? 0u : (depth == 16 ? 65535u : 255u));
                } else if (ct == 2) {
                    const uint32_t r = sample(0), g = sample(1), b = sample(2);
                    put(0, r); put(1, g); put(2, b);
                    if (out.channels == 4) put(3, (r == tr && g == tg && b == tb) ? 0u : (depth == 16 ? 65535u : 255u));
                } else {
                    for (int c = 0; c < sch; ++c) put(c, sample(c));
                }
            }
            std::swap(prev, cur);
        }
    }
    return true;
}

// ---------------------------------------------------------------- BMP
bool decode_bmp(const uint8_t* b, size_t n, Pixels& out, std::string& err) {
    out = Pixels{};
    if (n < 54 || b[0] != 'B' || b[1] != 'M') { err = "not a BMP"; return false; }
    const uint32_t off = le32(b + 10), hsz = le32(b + 14);
    const int32_t sw = int32_t(le32(b + 18)), sh = int32_t(le32(b + 22));
    const uint16_t bpp = le16(b + 28); const uint32_t compr = le32(b + 30);
    if (hsz < 40 || sw <= 0 || sh == 0 || sh == INT32_MIN) { err = "unsupported BMP header"; return false; }
    const uint32_t w = uint32_t(sw), h = uint32_t(sh < 0 ? -sh : sh);
    if (uint64_t(w) * h > MAX_PIXELS) { err = "BMP size out of range"; return false; }
    const bool pal = bpp == 1 || bpp == 4 || bpp == 8;
    if (!((pal && compr == 0) || (bpp == 24 && compr == 0) || (bpp == 32 && (compr == 0 || compr == 3)))) {
        err = "unsupported BMP (1/4/8-bit palette, 24 or 32 bit uncompressed expected)"; return false;
    }
    if (compr == 3 && (n < 66 || le32(b + 54) != 0x00FF0000u || le32(b + 58) != 0x0000FF00u || le32(b + 62) != 0x000000FFu)) {
        err = "unsupported BMP colour masks"; return false;
    }
    const bool top_down = sh < 0;
    const size_t stride = ((size_t(w) * bpp + 31) / 32) * 4;
    if (off > n || stride * h > n - off) { err = "BMP is truncated"; return false; }
    std::vector<uint8_t> palette;
    if (pal) {
        uint32_t entries = le32(b + 46); if (!entries || entries > (1u << bpp)) entries = 1u << bpp;
        const size_t ps = 14 + size_t(hsz);
        if (ps + size_t(entries) * 4 > off) { err = "BMP palette missing"; return false; }
        palette.assign(b + ps, b + ps + size_t(entries) * 4);
    }
    bool alpha = false;
    // BI_RGB: the fourth byte is unused. Alpha only with BI_BITFIELDS and an alpha mask in a V4/V5 header, and
    // even then a picture whose alpha bytes are all 0 is taken as opaque (common in files of that kind).
    if (bpp == 32 && compr == 3 && hsz >= 56 && n >= 70 && le32(b + 66) == 0xFF000000u) {
        for (uint32_t y = 0; y < h && !alpha; ++y) { const uint8_t* s = b + off + y * stride; for (uint32_t x = 0; x < w; ++x) if (s[4 * x + 3]) { alpha = true; break; } }
    }
    out.width = w; out.height = h; out.bits = 8; out.channels = alpha ? 4 : 3;
    out.data.assign(size_t(w) * h * size_t(out.channels), 0);
    for (uint32_t y = 0; y < h; ++y) {
        const uint8_t* s = b + off + size_t(top_down ? y : h - 1 - y) * stride;
        uint8_t* d = &out.data[size_t(y) * w * size_t(out.channels)];
        for (uint32_t x = 0; x < w; ++x, d += out.channels) {
            if (pal) {
                const size_t bit = size_t(x) * bpp;
                const uint32_t i = (uint32_t(s[bit >> 3]) >> (8 - bpp - int(bit & 7))) & ((1u << bpp) - 1u);
                if (size_t(i) * 4 + 3 > palette.size()) { err = "BMP palette index out of range"; return false; }
                d[0] = palette[4 * i + 2]; d[1] = palette[4 * i + 1]; d[2] = palette[4 * i];
            } else {
                const uint8_t* px = s + size_t(x) * (bpp / 8);
                d[0] = px[2]; d[1] = px[1]; d[2] = px[0]; if (alpha) d[3] = px[3];
            }
        }
    }
    return true;
}

} // namespace lxvoxel::container::img
