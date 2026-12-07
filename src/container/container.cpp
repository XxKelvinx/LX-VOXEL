#include "container/container.hpp"

#include <algorithm>
#include <cctype>
#include <cstring>

namespace lxvoxel::container {

uint32_t crc32(const uint8_t* p, size_t n, uint32_t crc) {
    static const auto table = [] {
        std::vector<uint32_t> t(256);
        for (uint32_t i = 0; i < 256; ++i) { uint32_t c = i; for (int k = 0; k < 8; ++k) c = (c & 1u) ? 0xEDB88320u ^ (c >> 1) : c >> 1; t[i] = c; }
        return t;
    }();
    crc = ~crc;
    for (size_t i = 0; i < n; ++i) crc = table[(crc ^ p[i]) & 255u] ^ (crc >> 8);
    return ~crc;
}

namespace {
struct Out {
    std::vector<uint8_t> v;
    void u8(uint8_t x) { v.push_back(x); }
    void u16(uint16_t x) { u8(uint8_t(x)); u8(uint8_t(x >> 8)); }
    void u32(uint32_t x) { u16(uint16_t(x)); u16(uint16_t(x >> 16)); }
    void u64(uint64_t x) { u32(uint32_t(x)); u32(uint32_t(x >> 32)); }
    void bytes(const void* p, size_t n) { const uint8_t* b = static_cast<const uint8_t*>(p); v.insert(v.end(), b, b + n); }
    void str16(const std::string& s) { const size_t n = std::min<size_t>(s.size(), 65535); u16(uint16_t(n)); bytes(s.data(), n); }
    void blob32(const void* p, size_t n) { u32(uint32_t(n)); bytes(p, n); }
};
struct In {
    const uint8_t* p; const uint8_t* e; bool ok = true;
    explicit In(const std::vector<uint8_t>& v) : p(v.data()), e(v.data() + v.size()) {}
    bool need(size_t n) { if (!ok || size_t(e - p) < n) { ok = false; return false; } return true; }
    uint8_t u8() { if (!need(1)) return 0; return *p++; }
    uint16_t u16() { const uint16_t a = u8(); return uint16_t(a | (uint16_t(u8()) << 8)); }
    uint32_t u32() { const uint32_t a = u16(); return a | (uint32_t(u16()) << 16); }
    uint64_t u64() { const uint64_t a = u32(); return a | (uint64_t(u32()) << 32); }
    std::string str16() { const uint16_t n = u16(); if (!need(n)) return {}; std::string s(reinterpret_cast<const char*>(p), n); p += n; return s; }
    std::string str32() { const uint32_t n = u32(); if (!need(n)) return {}; std::string s(reinterpret_cast<const char*>(p), n); p += n; return s; }
    std::vector<uint8_t> blob32() { const uint32_t n = u32(); if (!need(n)) return {}; std::vector<uint8_t> b(p, p + n); p += n; return b; }
};
uint16_t rd16(const uint8_t* p) { return uint16_t(p[0] | (p[1] << 8)); }
uint32_t rd32(const uint8_t* p) { return uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) | (uint32_t(p[3]) << 24); }
} // namespace

const std::string* TrackInfo::tag(const std::string& key) const {
    for (const auto& t : tags) {
        if (t.key.size() != key.size()) continue;
        bool eq = true;
        for (size_t i = 0; i < key.size() && eq; ++i) eq = std::toupper(uint8_t(t.key[i])) == std::toupper(uint8_t(key[i]));
        if (eq) return &t.value;
    }
    return nullptr;
}

const char* compression_name(uint8_t c) {
    switch (c) { case COMP_LOSSLESS: return "lossless"; case COMP_LOSSY: return "lossy"; }
    return "unknown";
}
bool is_jxl(const uint8_t* p, size_t n) {
    static const uint8_t box[12] = {0, 0, 0, 0x0C, 'J', 'X', 'L', ' ', 0x0D, 0x0A, 0x87, 0x0A};
    return (n >= 2 && p[0] == 0xFF && p[1] == 0x0A) || (n >= 12 && std::memcmp(p, box, 12) == 0);
}

std::vector<uint8_t> encode(const StreamInfo& s) {
    Out o; o.u16(VERSION); o.u8(s.live ? 1 : 0); o.u8(0); o.u32(s.generation); o.str16(s.name); return o.v;
}
bool decode(const std::vector<uint8_t>& p, StreamInfo& s) {
    In i(p); const uint16_t ver = i.u16(); s.live = (i.u8() & 1u) != 0; i.u8(); s.generation = i.u32(); s.name = i.str16();
    return i.ok && ver == VERSION;
}

std::vector<uint8_t> encode(const TrackInfo& t) {
    Out o;
    o.u16(VERSION); o.u32(t.serial); o.u8(t.codec); o.u8(t.channels); o.u32(t.sample_rate); o.u64(t.samples); o.u32(t.delay);
    o.u32(t.bitrate); o.u32(t.packets); o.u64(t.audio_bytes); o.u64(t.play_from);
    const size_t nt = std::min<size_t>(t.tags.size(), 1024);
    o.u16(uint16_t(nt));
    for (size_t k = 0; k < nt; ++k) { o.str16(t.tags[k].key); o.blob32(t.tags[k].value.data(), t.tags[k].value.size()); }
    o.u8(t.covers);
    o.blob32(t.setup.data(), t.setup.size());
    return o.v;
}
bool decode(const std::vector<uint8_t>& p, TrackInfo& t) {
    In i(p);
    const uint16_t ver = i.u16();
    t.serial = i.u32(); t.codec = i.u8(); t.channels = i.u8(); t.sample_rate = i.u32(); t.samples = i.u64(); t.delay = i.u32();
    t.bitrate = i.u32(); t.packets = i.u32(); t.audio_bytes = i.u64(); t.play_from = i.u64();
    const uint16_t nt = i.u16(); t.tags.clear();
    for (uint16_t k = 0; k < nt && i.ok; ++k) { Tag g; g.key = i.str16(); g.value = i.str32(); t.tags.push_back(std::move(g)); }
    t.covers = i.u8();
    t.setup = i.blob32();
    return i.ok && ver == VERSION && t.channels >= 1 && t.channels <= 8 && t.sample_rate > 0;
}

std::vector<uint8_t> encode(const Cover& c) {
    Out o;
    o.u8(c.index); o.u8(c.picture_type); o.u8(c.compression); o.u8(0); o.u32(c.width); o.u32(c.height);
    o.str16(c.description);
    o.blob32(c.data.data(), c.data.size());
    return o.v;
}
bool decode(const std::vector<uint8_t>& p, Cover& c) {
    In i(p);
    c.index = i.u8(); c.picture_type = i.u8(); c.compression = i.u8(); i.u8(); c.width = i.u32(); c.height = i.u32();
    c.description = i.str16();
    c.data = i.blob32();
    return i.ok && is_jxl(c.data.data(), c.data.size());
}

std::vector<uint8_t> make_setup(const uint8_t* h, size_t hn, const std::vector<uint8_t>& inf, const std::vector<uint8_t>& ps) {
    Out o; o.blob32(h, hn); o.blob32(inf.data(), inf.size()); o.blob32(ps.data(), ps.size()); return o.v;
}
bool split_setup(const std::vector<uint8_t>& s, std::vector<uint8_t>& h, std::vector<uint8_t>& inf, std::vector<uint8_t>& ps) {
    In i(s); h = i.blob32(); inf = i.blob32(); ps = i.blob32(); return i.ok;
}

bool Writer::put(uint8_t type, const uint8_t* payload, size_t n, uint8_t flags) {
    if (n > MAX_PAYLOAD) return false;
    if (type == TRACK || type == STREAM) seq_ = 0;
    uint8_t h[HEADER_BYTES];
    const uint32_t sync = SYNC, len = uint32_t(n); const uint16_t seq = seq_++;
    std::memcpy(h, &sync, 4); h[4] = type; h[5] = flags; std::memcpy(h + 6, &seq, 2); std::memcpy(h + 8, &len, 4);
    const uint16_t hc = uint16_t(crc32(h, 12)); std::memcpy(h + 12, &hc, 2); h[14] = h[15] = 0;
    const uint32_t pc = crc32(payload, n);
    bool ok = sink_(h, HEADER_BYTES) && (n == 0 || sink_(payload, n)) && sink_(reinterpret_cast<const uint8_t*>(&pc), 4);
    bytes_ += OVERHEAD + n;
    return ok;
}

void Reader::feed(const uint8_t* p, size_t n) {
    if (pos_ > (1u << 20) && pos_ * 2 > buf_.size()) { buf_.erase(buf_.begin(), buf_.begin() + std::ptrdiff_t(pos_)); pos_ = 0; }
    buf_.insert(buf_.end(), p, p + n);
}

bool Reader::next(Packet& out) {
    for (;;) {
        const size_t avail = buf_.size() - pos_;
        if (avail < HEADER_BYTES) return false;
        const uint8_t* b = buf_.data() + pos_;
        const uint32_t n = rd32(b + 8);
        const bool head_ok = rd32(b) == SYNC && rd16(b + 12) == uint16_t(crc32(b, 12)) && rd16(b + 14) == 0
            && n <= (b[4] == AUDIO ? MAX_AUDIO_PAYLOAD : MAX_PAYLOAD);
        if (!head_ok) {
            size_t k = 1;
            while (k + 4 <= avail && rd32(b + k) != SYNC) ++k;
            if (k + 4 > avail) k = avail - 3;
            pos_ += k; skipped_ += k;
            continue;
        }
        if (avail < size_t(OVERHEAD) + n) return false;
        if (rd32(b + HEADER_BYTES + n) != crc32(b + HEADER_BYTES, n)) { pos_ += 1; skipped_ += 1; continue; }
        out.type = b[4]; out.flags = b[5]; out.seq = rd16(b + 6);
        out.payload.assign(b + HEADER_BYTES, b + HEADER_BYTES + n);
        pos_ += OVERHEAD + n;
        return true;
    }
}

bool is_container(const uint8_t* p, size_t n) { return n >= 4 && rd32(p) == SYNC; }

bool parse(const uint8_t* p, size_t n, File& out, std::string& err) {
    out = File{};
    Reader r; r.feed(p, n);
    Packet pk; Track* cur = nullptr; uint16_t expect = 0; bool broken = false;
    while (r.next(pk)) {
        if (pk.type == STREAM) { if (!decode(pk.payload, out.stream)) ++out.bad; continue; }
        if (pk.type == TRACK) {
            out.tracks.emplace_back();
            cur = &out.tracks.back(); expect = 1; broken = false;
            if (!decode(pk.payload, cur->info)) { ++out.bad; out.tracks.pop_back(); cur = nullptr; }
            continue;
        }
        if (pk.type == END) { out.ended = true; cur = nullptr; continue; }
        if (!cur) continue;
        if (pk.seq != expect) broken = true;
        expect = uint16_t(pk.seq + 1);
        if (pk.type == COVER) { Cover c; if (decode(pk.payload, c)) cur->covers.push_back(std::move(c)); else ++out.bad; }
        else if (pk.type == AUDIO) { if (!broken) cur->frames.push_back(std::move(pk.payload)); }
        else if (pk.type == TRACK_END) { cur->complete = !broken && cur->frames.size() == cur->info.packets; cur = nullptr; }
    }
    out.skipped = r.skipped();
    if (out.tracks.empty()) { err = "no track in the .voxel container"; return false; }
    return true;
}

std::vector<uint8_t> write(const File& f) {
    std::vector<uint8_t> v;
    Writer w([&](const uint8_t* p, size_t n) { v.insert(v.end(), p, p + n); return true; });
    w.put(STREAM, encode(f.stream));
    for (const auto& t : f.tracks) {
        TrackInfo ti = t.info; ti.covers = uint8_t(std::min<size_t>(t.covers.size(), 255)); ti.packets = uint32_t(t.frames.size());
        ti.audio_bytes = 0; for (const auto& fr : t.frames) ti.audio_bytes += fr.size();
        w.put(TRACK, encode(ti));
        for (size_t k = 0; k < ti.covers; ++k) w.put(COVER, encode(t.covers[k]));
        for (const auto& fr : t.frames) w.put(AUDIO, fr);
        w.put(TRACK_END, nullptr, 0);
    }
    w.put(END, nullptr, 0);
    return v;
}

} // namespace lxvoxel::container
