// The .voxel container (v0.65): music only, gapless, streamable, with covers.
//
// A .voxel file or stream is a sequence of packets. A track is TRACK, its COVER packets, one AUDIO packet per LX
// superframe and TRACK_END. Tracks follow each other without a gap: a player plays exactly TrackInfo::samples samples
// of every track, one after the other. The same bytes work as a file, a pipe and a TCP stream; a reader
// resynchronises on the sync word after damage (header check, payload CRC-32).
//
// Packet: 0 u32 sync "VOXL" | 4 u8 type | 5 u8 flags | 6 u16 seq (per track, counts every packet) | 8 u32 payload
// bytes | 12 u16 low half of the CRC-32 of bytes 0..11 | 14 u16 0 | 16 payload | u32 CRC-32 of the payload.
// All numbers little-endian. 20 bytes per packet; one AUDIO packet per superframe (32 blocks, about 0.68 s).
#pragma once
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace lxvoxel::container {

constexpr uint32_t SYNC = 0x4c584f56u;          // "VOXL"
constexpr uint32_t HEADER_BYTES = 16;
constexpr uint32_t OVERHEAD = HEADER_BYTES + 4;
constexpr uint32_t MAX_PAYLOAD = 64u << 20;     // 64 MiB (a large cover fits)
constexpr uint32_t MAX_AUDIO_PAYLOAD = (1u << 17) + 64;
constexpr uint16_t VERSION = 1;

enum Type : uint8_t {
    STREAM = 1,     // stream information; first packet of a file and of every live connection
    TRACK = 2,      // a track begins: codec setup, exact length, tags, number of covers
    COVER = 3,      // one cover picture of the current track
    AUDIO = 4,      // one LX superframe of the current track
    TRACK_END = 5,  // the track is complete; the next one follows without a gap
    END = 6         // end of the stream
};
enum Flags : uint8_t {
    F_CATCHUP = 1,  // live: TRACK sent to a listener who joined in the middle; TrackInfo::play_from says where to start
};
enum Codec : uint8_t { CODEC_LX = 1 };

// Covers are JPEG XL only (a JPEG is stored through JPEG XL's lossless JPEG recompression, see container/cover.hpp)
enum CoverCompression : uint8_t { COMP_UNKNOWN = 0, COMP_LOSSLESS = 1, COMP_LOSSY = 2 };

struct Tag { std::string key, value; };   // Vorbis-comment keys: TITLE, ARTIST, ALBUM, TRACKNUMBER, ...

struct StreamInfo {
    bool live = false;
    uint32_t generation = 0;
    std::string name;               // album or playlist name
};

struct TrackInfo {
    uint32_t serial = 0;            // running number of the track in the stream (1, 2, ...)
    uint8_t codec = CODEC_LX;
    uint8_t channels = 2;
    uint32_t sample_rate = 48000;
    uint64_t samples = 0;           // exact length per channel after the decoder (gapless)
    uint32_t delay = 0;             // samples to drop at the start (0 for LX-VOXEL)
    uint32_t bitrate = 0;           // audio bit/s (information)
    uint32_t packets = 0;           // number of AUDIO packets
    uint64_t audio_bytes = 0;       // sum of their payloads
    uint64_t play_from = 0;         // live catch-up: first sample to play; 0 otherwise
    std::vector<Tag> tags;
    uint8_t covers = 0;             // COVER packets that follow
    std::vector<uint8_t> setup;     // LX: u32 n + .voxel header, u32 n + INF entry, u32 n + PS entry
    const std::string* tag(const std::string& key) const;
};

struct Cover {
    uint8_t index = 0;
    uint8_t picture_type = 3;       // as in ID3v2 / FLAC: 3 = front cover, 4 = back, 0 = other
    uint8_t compression = COMP_UNKNOWN;
    uint32_t width = 0, height = 0;
    std::string description;
    std::vector<uint8_t> data;      // a JPEG XL picture (codestream or container)
};
constexpr const char* COVER_MIME = "image/jxl";

const char* compression_name(uint8_t c);
bool is_jxl(const uint8_t* p, size_t n);

uint32_t crc32(const uint8_t* p, size_t n, uint32_t crc = 0);

std::vector<uint8_t> encode(const StreamInfo& s);
std::vector<uint8_t> encode(const TrackInfo& t);
std::vector<uint8_t> encode(const Cover& c);
bool decode(const std::vector<uint8_t>& p, StreamInfo& s);
bool decode(const std::vector<uint8_t>& p, TrackInfo& t);
bool decode(const std::vector<uint8_t>& p, Cover& c);

// LX setup inside TrackInfo::setup
std::vector<uint8_t> make_setup(const uint8_t* header, size_t header_bytes, const std::vector<uint8_t>& inf, const std::vector<uint8_t>& ps);
bool split_setup(const std::vector<uint8_t>& setup, std::vector<uint8_t>& header, std::vector<uint8_t>& inf, std::vector<uint8_t>& ps);

// Writer: packets to a sink; counts the per-track packet numbers.
class Writer {
public:
    using Sink = std::function<bool(const uint8_t*, size_t)>;
    explicit Writer(Sink sink) : sink_(std::move(sink)) {}
    bool put(uint8_t type, const uint8_t* payload, size_t n, uint8_t flags = 0);
    bool put(uint8_t type, const std::vector<uint8_t>& payload, uint8_t flags = 0) { return put(type, payload.data(), payload.size(), flags); }
    uint64_t bytes() const { return bytes_; }
private:
    Sink sink_;
    uint16_t seq_ = 0;
    uint64_t bytes_ = 0;
};

// Reader: feed bytes in any pieces, take whole packets. Damage is skipped up to the next valid packet.
struct Packet { uint8_t type = 0, flags = 0; uint16_t seq = 0; std::vector<uint8_t> payload; };
class Reader {
public:
    void feed(const uint8_t* p, size_t n);
    bool next(Packet& out);         // false: needs more bytes
    uint64_t skipped() const { return skipped_; }
private:
    std::vector<uint8_t> buf_;
    size_t pos_ = 0;
    uint64_t skipped_ = 0;
};

bool is_container(const uint8_t* p, size_t n);

// A whole container in memory
struct Track {
    TrackInfo info;
    std::vector<Cover> covers;
    std::vector<std::vector<uint8_t>> frames;   // AUDIO payloads (LX superframes)
    bool complete = false;                      // TRACK_END seen and every packet present
};
struct File {
    StreamInfo stream;
    std::vector<Track> tracks;
    uint64_t skipped = 0, bad = 0;
    bool ended = false;
};
bool parse(const uint8_t* p, size_t n, File& out, std::string& err);
// The bytes of a container: STREAM, every track (TRACK, COVER..., AUDIO..., TRACK_END), END.
std::vector<uint8_t> write(const File& f);

} // namespace lxvoxel::container
