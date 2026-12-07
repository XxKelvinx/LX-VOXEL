// Picture detection and the JPEG XL header reader of the cover packets; conversion goes through cover_jxl.cpp.
#include "container/cover.hpp"

#include <cstring>

namespace lxvoxel::container::img {

static uint32_t be32(const uint8_t* p) { return (uint32_t(p[0]) << 24) | (uint32_t(p[1]) << 16) | (uint32_t(p[2]) << 8) | p[3]; }

Source detect(const uint8_t* p, size_t n) {
    if (n >= 3 && p[0] == 0xFF && p[1] == 0xD8 && p[2] == 0xFF) return SRC_JPEG;
    static const uint8_t png[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    if (n >= 8 && std::memcmp(p, png, 8) == 0) return SRC_PNG;
    if (n >= 2 && p[0] == 0xFF && p[1] == 0x0A) return SRC_JXL;
    static const uint8_t jxlbox[12] = {0, 0, 0, 0x0C, 'J', 'X', 'L', ' ', 0x0D, 0x0A, 0x87, 0x0A};
    if (n >= 12 && std::memcmp(p, jxlbox, 12) == 0) return SRC_JXL;
    if (n >= 54 && p[0] == 'B' && p[1] == 'M') return SRC_BMP;
    return SRC_UNKNOWN;
}

// ---------------------------------------------------------------- JPEG XL header
namespace {
struct Bits {
    const uint8_t* p; size_t n; size_t pos = 0; bool ok = true;
    uint32_t get(int k) {
        uint32_t v = 0;
        for (int i = 0; i < k; ++i) {
            if (pos >= n * 8) { ok = false; return 0; }
            v |= uint32_t((p[pos >> 3] >> (pos & 7)) & 1u) << i;
            ++pos;
        }
        return v;
    }
    bool b() { return get(1) != 0; }
};
// U32 with four distributions; each is (bits, offset); bits 0 means the constant offset.
uint32_t u32(Bits& r, const int d[4][2]) { const uint32_t s = r.get(2); return r.get(d[s][0]) + uint32_t(d[s][1]); }

bool size_header(Bits& r, uint32_t& w, uint32_t& h) {
    static const int d[4][2] = {{9, 1}, {13, 1}, {18, 1}, {30, 1}};
    const bool small = r.b();
    h = small ? (r.get(5) + 1) * 8 : u32(r, d);
    const uint32_t ratio = r.get(3);
    if (ratio == 0) w = small ? (r.get(5) + 1) * 8 : u32(r, d);
    else {
        static const uint32_t num[8] = {0, 1, 12, 4, 3, 16, 5, 2}, den[8] = {0, 1, 10, 3, 2, 9, 4, 1};
        w = uint32_t(uint64_t(h) * num[ratio] / den[ratio]);
    }
    return r.ok;
}
void preview_header(Bits& r) {
    static const int d8[4][2] = {{0, 16}, {0, 32}, {5, 1}, {9, 33}};
    static const int d[4][2] = {{6, 1}, {8, 65}, {10, 321}, {12, 1345}};
    const bool div8 = r.b();
    if (div8) u32(r, d8); else u32(r, d);
    if (r.get(3) == 0) { if (div8) u32(r, d8); else u32(r, d); }
}
void animation_header(Bits& r) {
    static const int a[4][2] = {{0, 100}, {0, 1000}, {10, 1}, {30, 1}};
    static const int b[4][2] = {{0, 1}, {0, 1001}, {8, 1}, {10, 1}};
    static const int c[4][2] = {{0, 0}, {3, 0}, {16, 0}, {32, 0}};
    u32(r, a); u32(r, b); u32(r, c); r.b();
}
// Finds the codestream inside a JXL container (box "jxlc", or the first "jxlp").
bool jxl_codestream(const uint8_t* p, size_t n, const uint8_t*& cs, size_t& cn) {
    if (n >= 2 && p[0] == 0xFF && p[1] == 0x0A) { cs = p; cn = n; return true; }
    size_t pos = 0;
    while (pos + 8 <= n) {
        uint64_t size = be32(p + pos); size_t hdr = 8;
        const char* type = reinterpret_cast<const char*>(p + pos + 4);
        if (size == 1) { if (pos + 16 > n) return false; size = (uint64_t(be32(p + pos + 8)) << 32) | be32(p + pos + 12); hdr = 16; }
        else if (size == 0) size = n - pos;
        if (size < hdr || pos + size > n) size = n - pos;
        if (std::memcmp(type, "jxlc", 4) == 0) { cs = p + pos + hdr; cn = size_t(size) - hdr; return cn >= 2; }
        if (std::memcmp(type, "jxlp", 4) == 0) { cs = p + pos + hdr + 4; cn = size_t(size) - hdr - 4; return cn >= 2; }
        pos += size_t(size);
    }
    return false;
}
} // namespace

static bool jxl_parse(const uint8_t* p, size_t n, uint32_t& w, uint32_t& h, uint8_t& comp, bool& alpha) {
    const uint8_t* cs = nullptr; size_t cn = 0;
    if (!jxl_codestream(p, n, cs, cn) || cs[0] != 0xFF || cs[1] != 0x0A) return false;
    Bits r{cs + 2, cn - 2};
    if (!size_header(r, w, h)) return false;
    comp = COMP_UNKNOWN; alpha = false;
    // ImageMetadata
    if (r.b()) { comp = COMP_LOSSY; return r.ok; }          // all_default: XYB
    if (r.b()) {                                            // extra_fields
        r.get(3);                                           // orientation
        if (r.b()) { uint32_t a, b; size_header(r, a, b); } // intrinsic size
        if (r.b()) preview_header(r);
        if (r.b()) animation_header(r);
    }
    // BitDepth
    static const int bi[4][2] = {{0, 8}, {0, 10}, {0, 12}, {6, 1}};
    static const int bf[4][2] = {{0, 32}, {0, 16}, {0, 24}, {6, 1}};
    if (r.b()) { u32(r, bf); r.get(4); } else u32(r, bi);
    r.b();                                                  // modular_16bit_buffers
    static const int ne[4][2] = {{0, 0}, {0, 1}, {4, 2}, {12, 1}};
    const uint32_t extra = u32(r, ne);
    for (uint32_t k = 0; k < extra; ++k) {
        if (!r.b()) return r.ok;                            // not the default alpha channel: give up, size is known
        alpha = true;
    }
    const bool xyb = r.b();
    if (r.ok) comp = xyb ? COMP_LOSSY : COMP_LOSSLESS;
    return r.ok;
}

bool jxl_info(const uint8_t* p, size_t n, uint32_t& w, uint32_t& h, uint8_t& comp) {
    bool alpha = false; w = h = 0; comp = COMP_UNKNOWN;
    return jxl_parse(p, n, w, h, comp, alpha) && w && h;
}

const char* source_name(Source s) {
    switch (s) { case SRC_JPEG: return "JPEG"; case SRC_PNG: return "PNG"; case SRC_JXL: return "JPEG XL"; case SRC_BMP: return "BMP"; default: break; }
    return "unknown";
}

bool parse_target(const std::string& s, Target& t) {
    if (s == "jxl-lossless" || s == "jxl" || s == "lossless") t = T_JXL_LOSSLESS;
    else if (s == "jxl-lossy" || s == "lossy") t = T_JXL_LOSSY;
    else return false;
    return true;
}

ToJxl& to_jxl_hook() { static ToJxl hook = nullptr; return hook; }
DecodeJxl& decode_jxl_hook() { static DecodeJxl hook = nullptr; return hook; }
bool have_jxl_encoder() { return to_jxl_hook() != nullptr; }

bool to_jxl(const std::vector<uint8_t>& in, Target t, double distance, Cover& out, std::string& err) {
    const Source s = detect(in.data(), in.size());
    if (s == SRC_UNKNOWN) { err = "unknown picture format (JPEG, PNG, BMP or JPEG XL expected)"; return false; }
    uint8_t comp = COMP_UNKNOWN; uint32_t w = 0, h = 0;
    if (s == SRC_JXL) {
        if (!jxl_info(in.data(), in.size(), w, h, comp)) { err = "cannot read the JPEG XL header"; return false; }
        if (!(t == T_JXL_LOSSY && distance > 0.0 && comp == COMP_LOSSLESS) || !to_jxl_hook()) {
            out.width = w; out.height = h; out.compression = comp; out.data = in;
            return true;
        }
    }
    if (!to_jxl_hook()) { err = std::string(source_name(s)) + " cover: this build has no libjxl, only JPEG XL covers can be stored"; return false; }
    std::vector<uint8_t> o;
    if (!to_jxl_hook()(in, s, t, distance, o, err)) return false;
    if (!jxl_info(o.data(), o.size(), w, h, comp)) { err = "libjxl wrote a header this reader does not understand"; return false; }
    out.width = w; out.height = h; out.data = std::move(o);
    // from the header: XYB means lossy; a recompressed JPEG is not XYB and counts as lossless (it comes back bit for
    // bit). Where this small parser stops early (e.g. 16-bit alpha), what was asked for.
    out.compression = comp != COMP_UNKNOWN ? comp
                    : (t == T_JXL_LOSSY && distance > 0.0) ? uint8_t(COMP_LOSSY) : uint8_t(COMP_LOSSLESS);
    return true;
}

} // namespace lxvoxel::container::img
