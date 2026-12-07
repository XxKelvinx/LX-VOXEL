// Streaming of the .voxel container: byte sources (file, stdin, tcp://host:port), a small TCP layer and the
// demultiplexer that turns a byte stream into tracks with running decoders (gapless playback while data arrives).
#pragma once
#include "container/lx_track.hpp"

#include <cstdio>
#include <deque>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace lxvoxel::container::io {

class Source {
public:
    virtual ~Source() = default;
    virtual size_t read(uint8_t* p, size_t n) = 0;   // 0 = end of stream
    virtual void close() {}
    virtual int64_t size() const { return -1; }      // bytes, -1 if unknown
};
std::unique_ptr<Source> open_source(const std::string& spec, std::string& err);   // path, "-" or tcp://host:port
bool read_file(const std::string& path, std::vector<uint8_t>& out);
bool write_file(const std::string& path, const std::vector<uint8_t>& data);

bool net_init();
// TCP: returns a socket handle as intptr_t (-1 on failure)
intptr_t tcp_connect(const std::string& host, int port, std::string& err);
intptr_t tcp_listen(int port, std::string& err);
intptr_t tcp_accept(intptr_t listener, int timeout_ms);            // -1 on timeout
bool tcp_send_all(intptr_t s, const uint8_t* p, size_t n);
void tcp_close(intptr_t s);
void set_binary_stdio();

// ---- demultiplexer
struct TrackState {
    uint32_t serial = 0;
    TrackInfo info;
    std::vector<Cover> covers;
    std::unique_ptr<Decoder> dec;
    bool ended = false;             // TRACK_END seen
    bool broken = false;            // packets missing: decoder cannot continue
    bool catchup = false;           // live: joined in the middle (info.play_from)
    uint32_t audio_packets = 0;
    std::vector<std::vector<uint8_t>> frames;   // kept only with keep_frames
    std::string error;
};

class Demux {
public:
    bool keep_frames = false;       // keep AUDIO payloads (to write .voxel files)
    bool run_decoders = true;       // start a decoder per track
    std::function<void(TrackState&)> on_track;      // a TRACK arrived (covers follow)
    std::function<void(TrackState&, const Cover&)> on_cover;
    std::function<void(TrackState&)> on_track_end;
    std::function<void(const StreamInfo&)> on_stream;
    std::function<void()> on_end;
    // feeds bytes; handles every complete packet
    void feed(const uint8_t* p, size_t n);
    void eof();                     // the source ended: unfinished tracks get finish()
    std::deque<std::shared_ptr<TrackState>> tracks;   // in order of arrival; the user pops what it no longer needs
    StreamInfo stream;
    bool ended = false;
    uint64_t packets = 0, bad_packets = 0;
    const Reader& reader() const { return reader_; }
private:
    void handle(Packet& pk);
    Reader reader_;
    std::shared_ptr<TrackState> cur_;
    uint16_t expect_ = 0;
};

} // namespace lxvoxel::container::io
