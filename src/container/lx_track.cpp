#include "container/lx_track.hpp"
#include "container/cover.hpp"

#include "bitstream/format.hpp"
#include "decoder/decoder_core.hpp"

#include <chrono>
#include <cstring>
#include <sstream>
#include <streambuf>

namespace lxvoxel::container {

namespace md = lxvoxel::metadata;

static const struct { md::Field f; const char* key; } kTags[] = {
    {md::Field::title, "TITLE"}, {md::Field::artist, "ARTIST"}, {md::Field::album, "ALBUM"},
    {md::Field::album_artist, "ALBUMARTIST"}, {md::Field::genre, "GENRE"}, {md::Field::date, "DATE"},
    {md::Field::track_number, "TRACKNUMBER"}, {md::Field::track_total, "TRACKTOTAL"},
    {md::Field::disc_number, "DISCNUMBER"}, {md::Field::disc_total, "DISCTOTAL"},
    {md::Field::composer, "COMPOSER"}, {md::Field::comment, "COMMENT"}, {md::Field::copyright, "COPYRIGHT"},
    {md::Field::encoder, "ENCODER"}};

bool split_superframes(const uint8_t* b, size_t end, uint32_t frame_count, std::vector<std::vector<uint8_t>>& out, std::string& err) {
    out.clear();
    const uint64_t nsf = (uint64_t(frame_count) + vox_beta::SUPERFRAME_FRAMES - 1) / vox_beta::SUPERFRAME_FRAMES;
    size_t pos = 0;
    for (uint64_t i = 0; i < nsf; ++i) {
        uint64_t acc = 0; unsigned bits = 0; size_t hp = pos;
        auto get = [&](unsigned n, uint32_t& v) {
            while (bits < n) { if (hp >= end) return false; acc |= uint64_t(b[hp++]) << bits; bits += 8; }
            v = uint32_t(acc & ((uint64_t(1) << n) - 1u)); acc >>= n; bits -= n; return true;
        };
        uint32_t payload = 0, sn = 0, mant = 0;
        if (!get(17, payload) || !get(4, sn) || (sn > 1 && !get(sn - 1, mant))) { err = "truncated superframe header"; return false; }
        const size_t total = (hp - pos) + payload;
        if (pos + total > end) { err = "truncated superframe " + std::to_string(i); return false; }
        out.emplace_back(b + pos, b + pos + total);
        pos += total;
    }
    if (pos != end) { err = "superframes end at byte " + std::to_string(pos) + " of " + std::to_string(end); return false; }
    return true;
}

void tags_from_metadata(const md::Metadata& m, std::vector<Tag>& tags) {
    if (!m.tags.empty()) {   // v0.65: every tag of the source, also keys the LX metadata block has no field for
        for (const auto& t : m.tags) if (!t.first.empty() && !t.second.empty()) tags.push_back({t.first, t.second});
        return;
    }
    for (const auto& e : m.text)
        for (const auto& k : kTags) if (k.f == e.field && !e.value.empty()) tags.push_back({k.key, e.value});
}

void metadata_from_track(const Track& t, md::Metadata& m) {
    m = md::Metadata{};
    for (const auto& tg : t.info.tags)
        for (const auto& k : kTags) if (tg.key == k.key) m.set(k.f, tg.value);
    std::vector<uint8_t> h;
    split_setup(t.info.setup, h, m.ext_inf, m.ext_ps);
    if (!t.covers.empty()) {
        const Cover& c = t.covers.front();
        m.has_cover = true;
        m.cover.picture_type = c.picture_type; m.cover.width = c.width; m.cover.height = c.height;
        m.cover.depth = 0;
        m.cover.mime_type = COVER_MIME; m.cover.description = c.description; m.cover.data = c.data;
    }
    m.audio_bytes = t.info.audio_bytes;
    m.average_bitrate_bps = t.info.bitrate;
}

std::optional<std::vector<Cover>>& encoder_covers() { static std::optional<std::vector<Cover>> c; return c; }

Track make_track(const uint8_t* header, size_t hn, std::vector<std::vector<uint8_t>> frames, const md::Metadata& m) {
    Track t;
    vox_beta::Header h{}; std::memcpy(&h, header, std::min(hn, sizeof h));
    TrackInfo& i = t.info;
    i.serial = 1; i.codec = CODEC_LX; i.channels = uint8_t(h.channels); i.sample_rate = h.sample_rate;
    i.samples = h.total_samples_per_channel; i.delay = 0;
    i.packets = uint32_t(frames.size());
    i.audio_bytes = 0; for (const auto& f : frames) i.audio_bytes += f.size();
    const uint64_t coded = hn + i.audio_bytes + m.ext_inf.size() + m.ext_ps.size();
    i.bitrate = i.samples ? uint32_t(double(coded) * 8.0 * i.sample_rate / double(i.samples) + 0.5) : 0;
    tags_from_metadata(m, i.tags);
    i.setup = make_setup(header, hn, m.ext_inf, m.ext_ps);
    if (encoder_covers()) {
        t.covers = *encoder_covers();
        if (t.covers.size() > 255) t.covers.resize(255);
        for (size_t k = 0; k < t.covers.size(); ++k) t.covers[k].index = uint8_t(k);
    } else if (m.has_cover && !m.cover.data.empty()) {
        // a file from before v0.65: its JPEG or PNG cover becomes JPEG XL where libjxl is linked (lxvoxel-mux);
        // elsewhere only a JPEG XL cover is listed (the C API still gives the original through get_cover_art)
        Cover c; std::string err;
        if (img::to_jxl(m.cover.data, img::T_JXL_LOSSLESS, 0.0, c, err)) {
            c.picture_type = uint8_t(m.cover.picture_type); c.description = m.cover.description;
            t.covers.push_back(std::move(c));
        }
    }
    i.covers = uint8_t(t.covers.size());
    t.frames = std::move(frames);
    t.complete = true;
    return t;
}

bool load_any(const uint8_t* p, size_t n, File& out, std::string& err) {
    if (is_container(p, n)) return parse(p, n, out, err);
    out = File{};
    vox_beta::Header h{};
    if (n < sizeof h) { err = "not a .voxel file (too short)"; return false; }
    std::memcpy(&h, p, sizeof h);
    if (h.magic != vox_beta::MAGIC || h.header_bytes != sizeof h) { err = "not a .voxel file"; return false; }
    std::istringstream in(std::string(reinterpret_cast<const char*>(p), n), std::ios::in | std::ios::binary);
    const md::Metadata m = md::read_vox(in, h.total_samples_per_channel, h.sample_rate);
    const uint64_t audio_end = m.audio_bytes ? m.audio_bytes : n;
    if (audio_end > n || audio_end < sizeof h) { err = "bad metadata locator"; return false; }
    std::vector<std::vector<uint8_t>> frames;
    if (!split_superframes(p + sizeof h, size_t(audio_end - sizeof h), h.frame_count, frames, err)) return false;
    out.tracks.push_back(make_track(p, sizeof h, std::move(frames), m));
    out.ended = true;
    return true;
}

std::vector<uint8_t> lx_stream(const Track& t) {
    std::vector<uint8_t> h, inf, ps;
    split_setup(t.info.setup, h, inf, ps);
    std::vector<uint8_t> s = h;
    for (const auto& f : t.frames) s.insert(s.end(), f.begin(), f.end());
    return s;
}

// ---------------------------------------------------------------- running decoder
static std::mutex& lx_lock() { static std::mutex m; return m; }

struct Decoder::Buf : std::streambuf {
    Decoder& d; std::vector<uint8_t> cur; bool first = true;
    explicit Buf(Decoder& dd) : d(dd) {}
    int_type underflow() override {
        for (;;) {
            if (gptr() < egptr()) return traits_type::to_int_type(*gptr());
            std::unique_lock<std::mutex> l(d.mu_);
            if (first) { first = false; cur = d.header_; }
            else {
                d.cv_.wait(l, [&] { return d.abort_ || d.fin_ || !d.queue_.empty(); });
                if (d.abort_ || d.queue_.empty()) return traits_type::eof();
                cur = std::move(d.queue_.front()); d.queue_.pop_front();
            }
            char* c = reinterpret_cast<char*>(cur.data());
            setg(c, c, c + cur.size());
        }
    }
};
struct Decoder::Impl { DecodedAudio audio; };

Decoder::Decoder() = default;
Decoder::~Decoder() { abort(); if (th_.joinable()) th_.join(); }

std::string Decoder::error() const { std::lock_guard<std::mutex> l(mu_); return error_; }

bool Decoder::start(const TrackInfo& info, std::string& err) {
    if (info.codec != CODEC_LX) { err = "codec " + std::to_string(info.codec) + " is not LX-VOXEL"; return false; }
    if (!split_setup(info.setup, header_, ext_inf_, ext_ps_) || header_.size() != sizeof(vox_beta::Header)) { err = "bad LX setup"; return false; }
    vox_beta::Header h{}; std::memcpy(&h, header_.data(), sizeof h);
    if (h.magic != vox_beta::MAGIC || h.major != vox_beta::MAJOR || (h.minor != vox_beta::MINOR && h.minor != 47)) {
        err = "LX-VOXEL bitstream " + std::to_string(h.major) + "." + std::to_string(h.minor) + " is not supported by this decoder";
        return false;
    }
    samples_ = h.total_samples_per_channel;
    impl_ = std::make_unique<Impl>();
    th_ = std::thread([this] { run(); });
    return true;
}
void Decoder::push(std::vector<uint8_t> sf) { { std::lock_guard<std::mutex> l(mu_); queue_.push_back(std::move(sf)); } cv_.notify_all(); }
void Decoder::finish() { { std::lock_guard<std::mutex> l(mu_); fin_ = true; } cv_.notify_all(); }
void Decoder::abort() { { std::lock_guard<std::mutex> l(mu_); abort_ = true; } cv_.notify_all(); }

uint64_t Decoder::wait_ready(uint64_t n, int ms) const {
    std::unique_lock<std::mutex> l(mu_);
    cv_.wait_for(l, std::chrono::milliseconds(ms), [&] { return ready() >= n || done(); });
    return ready();
}

void Decoder::run() {
    std::lock_guard<std::mutex> one(lx_lock());
    Buf buf(*this);
    std::istream in(&buf);
    auto& a = impl_->audio;
    a.progress = [&](uint64_t n) {
        if (!pcm_.load()) pcm_.store(a.pcm.data(), std::memory_order_release);
        { std::lock_guard<std::mutex> l(mu_); ready_.store(n, std::memory_order_release); }
        cv_.notify_all();
    };
    md::Metadata setup; setup.ext_inf = ext_inf_; setup.ext_ps = ext_ps_;
    try {
        bool stop = false; { std::lock_guard<std::mutex> l(mu_); stop = abort_; }
        if (stop) throw std::runtime_error("aborted");
        decode_stream_setup(in, a, setup);
        if (a.samples_per_channel != samples_ || ready() < samples_) throw std::runtime_error("stream ended early");
    } catch (const std::exception& e) {
        std::lock_guard<std::mutex> l(mu_);
        error_ = abort_ ? "aborted" : e.what();
        failed_.store(true);
    }
    { std::lock_guard<std::mutex> l(mu_); done_.store(true, std::memory_order_release); }
    cv_.notify_all();
}

} // namespace lxvoxel::container
