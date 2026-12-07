#include "container/stream.hpp"

#include <cstring>
#include <fstream>

#ifdef _WIN32
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <winsock2.h>
#  include <ws2tcpip.h>
#  include <windows.h>
#  include <fcntl.h>
#  include <io.h>
#else
#  include <arpa/inet.h>
#  include <netdb.h>
#  include <netinet/in.h>
#  include <netinet/tcp.h>
#  include <sys/select.h>
#  include <sys/socket.h>
#  include <unistd.h>
using SOCKET = int;
constexpr int INVALID_SOCKET = -1;
#  define closesocket ::close
#  define SD_BOTH SHUT_RDWR
#endif
#include <algorithm>
#include <cstdlib>

namespace lxvoxel::container::io {

// ---------------------------------------------------------------- files and stdin
namespace {
class FileSource : public Source {
public:
    FILE* f = nullptr; bool own = true; int64_t sz = -1;
    ~FileSource() override { close(); }
    size_t read(uint8_t* p, size_t n) override { return f ? std::fread(p, 1, n, f) : 0; }
    void close() override { if (f && own) std::fclose(f); f = nullptr; }
    int64_t size() const override { return sz; }
};
class TcpSource : public Source {
public:
    intptr_t s = -1;
    ~TcpSource() override { close(); }
    size_t read(uint8_t* p, size_t n) override {
        if (s < 0) return 0;
        const int r = int(::recv(SOCKET(s), reinterpret_cast<char*>(p), int(std::min<size_t>(n, 1 << 20)), 0));
        return r > 0 ? size_t(r) : 0;
    }
    void close() override { if (s >= 0) tcp_close(s); s = -1; }
};
} // namespace

void set_binary_stdio() {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
}

std::unique_ptr<Source> open_source(const std::string& spec, std::string& err) {
    if (spec.rfind("tcp://", 0) == 0) {
        const std::string hp = spec.substr(6);
        const size_t c = hp.rfind(':');
        if (c == std::string::npos) { err = "tcp://HOST:PORT expected"; return nullptr; }
        auto t = std::make_unique<TcpSource>();
        t->s = tcp_connect(hp.substr(0, c), std::atoi(hp.c_str() + c + 1), err);
        if (t->s < 0) return nullptr;
        return t;
    }
    auto f = std::make_unique<FileSource>();
    if (spec == "-") { set_binary_stdio(); f->f = stdin; f->own = false; return f; }
#ifdef _WIN32
    const int wn = MultiByteToWideChar(CP_UTF8, 0, spec.c_str(), -1, nullptr, 0);
    std::wstring w(size_t(wn > 0 ? wn : 1), L'\0'); MultiByteToWideChar(CP_UTF8, 0, spec.c_str(), -1, w.data(), wn);
    f->f = _wfopen(w.c_str(), L"rb");
#else
    f->f = std::fopen(spec.c_str(), "rb");
#endif
    if (!f->f) { err = "cannot open " + spec; return nullptr; }
    std::fseek(f->f, 0, SEEK_END); 
#ifdef _WIN32
    f->sz = _ftelli64(f->f);
#else
    f->sz = int64_t(ftello(f->f));
#endif
    std::fseek(f->f, 0, SEEK_SET);
    return f;
}

bool read_file(const std::string& path, std::vector<uint8_t>& out) {
    std::string err; auto s = open_source(path, err);
    if (!s) return false;
    out.clear(); uint8_t buf[1 << 16];
    for (;;) { const size_t n = s->read(buf, sizeof buf); if (!n) break; out.insert(out.end(), buf, buf + n); }
    return true;
}
bool write_file(const std::string& path, const std::vector<uint8_t>& data) {
#ifdef _WIN32
    const int wn = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, nullptr, 0);
    std::wstring w(size_t(wn > 0 ? wn : 1), L'\0'); MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, w.data(), wn);
    FILE* f = _wfopen(w.c_str(), L"wb");
#else
    FILE* f = std::fopen(path.c_str(), "wb");
#endif
    if (!f) return false;
    const bool ok = std::fwrite(data.data(), 1, data.size(), f) == data.size();
    return std::fclose(f) == 0 && ok;
}

// ---------------------------------------------------------------- TCP
bool net_init() {
#ifdef _WIN32
    static bool done = false;
    if (!done) { WSADATA w; if (WSAStartup(MAKEWORD(2, 2), &w) != 0) return false; done = true; }
#endif
    return true;
}
intptr_t tcp_connect(const std::string& host, int port, std::string& err) {
    if (!net_init()) { err = "WSAStartup failed"; return -1; }
    addrinfo hints{}; hints.ai_family = AF_UNSPEC; hints.ai_socktype = SOCK_STREAM;
    addrinfo* res = nullptr;
    if (getaddrinfo(host.c_str(), std::to_string(port).c_str(), &hints, &res) != 0 || !res) { err = "cannot resolve " + host; return -1; }
    SOCKET s = INVALID_SOCKET;
    for (addrinfo* a = res; a; a = a->ai_next) {
        s = socket(a->ai_family, a->ai_socktype, a->ai_protocol);
        if (s == INVALID_SOCKET) continue;
        if (connect(s, a->ai_addr, int(a->ai_addrlen)) == 0) break;
        closesocket(s); s = INVALID_SOCKET;
    }
    freeaddrinfo(res);
    if (s == INVALID_SOCKET) { err = "cannot connect to " + host + ":" + std::to_string(port); return -1; }
    int one = 1; setsockopt(s, IPPROTO_TCP, TCP_NODELAY, reinterpret_cast<const char*>(&one), sizeof one);
    return intptr_t(s);
}
intptr_t tcp_listen(int port, std::string& err) {
    if (!net_init()) { err = "WSAStartup failed"; return -1; }
    SOCKET s = socket(AF_INET, SOCK_STREAM, IPPROTO_TCP);
    if (s == INVALID_SOCKET) { err = "socket failed"; return -1; }
    int one = 1; setsockopt(s, SOL_SOCKET, SO_REUSEADDR, reinterpret_cast<const char*>(&one), sizeof one);
    sockaddr_in a{}; a.sin_family = AF_INET; a.sin_port = htons(uint16_t(port)); a.sin_addr.s_addr = htonl(INADDR_ANY);
    if (bind(s, reinterpret_cast<sockaddr*>(&a), sizeof a) != 0 || listen(s, 16) != 0) { closesocket(s); err = "cannot listen on port " + std::to_string(port); return -1; }
    return intptr_t(s);
}
intptr_t tcp_accept(intptr_t l, int timeout_ms) {
    fd_set fs; FD_ZERO(&fs); FD_SET(SOCKET(l), &fs);
    timeval tv{timeout_ms / 1000, (timeout_ms % 1000) * 1000};
    if (select(int(l) + 1, &fs, nullptr, nullptr, &tv) <= 0) return -1;
    SOCKET c = accept(SOCKET(l), nullptr, nullptr);
    if (c == INVALID_SOCKET) return -1;
    int one = 1; setsockopt(c, IPPROTO_TCP, TCP_NODELAY, reinterpret_cast<const char*>(&one), sizeof one);
    return intptr_t(c);
}
bool tcp_send_all(intptr_t s, const uint8_t* p, size_t n) {
    while (n) {
        #ifdef _WIN32
        const int r = ::send(SOCKET(s), reinterpret_cast<const char*>(p), int(std::min<size_t>(n, 1 << 20)), 0);
#else
        const int r = int(::send(SOCKET(s), p, std::min<size_t>(n, 1 << 20), MSG_NOSIGNAL));
#endif
        if (r <= 0) return false;
        p += r; n -= size_t(r);
    }
    return true;
}
void tcp_close(intptr_t s) { if (s >= 0) { shutdown(SOCKET(s), SD_BOTH); closesocket(SOCKET(s)); } }

// ---------------------------------------------------------------- demultiplexer
void Demux::feed(const uint8_t* p, size_t n) {
    reader_.feed(p, n);
    Packet pk;
    while (reader_.next(pk)) handle(pk);
}

void Demux::eof() {
    for (auto& t : tracks) if (t->dec && !t->ended) t->dec->finish();
}

void Demux::handle(Packet& pk) {
    ++packets;
    switch (pk.type) {
    case STREAM: {
        StreamInfo s; if (!decode(pk.payload, s)) { ++bad_packets; return; }
        stream = s; if (on_stream) on_stream(s);
        return;
    }
    case TRACK: {
        TrackInfo info;
        if (!decode(pk.payload, info)) { ++bad_packets; cur_.reset(); return; }
        if (cur_ && cur_->serial == info.serial) return;            // repeated
        if (cur_ && !cur_->ended && cur_->dec) cur_->dec->finish();  // the old one is cut off
        auto t = std::make_shared<TrackState>();
        t->serial = info.serial; t->info = std::move(info);
        t->catchup = (pk.flags & F_CATCHUP) != 0;
        if (run_decoders) {
            t->dec = std::make_unique<Decoder>();
            if (!t->dec->start(t->info, t->error)) t->dec.reset();
        }
        cur_ = t; tracks.push_back(t); expect_ = uint16_t(pk.seq + 1);
        if (on_track) on_track(*t);
        return;
    }
    case END:
        ended = true;
        if (cur_ && !cur_->ended && cur_->dec) cur_->dec->finish();
        if (on_end) on_end();
        return;
    default: break;
    }
    if (!cur_) return;
    if (pk.seq != expect_ && !cur_->broken) {        // a packet of this track is missing: the rest cannot be decoded
        cur_->broken = true; cur_->error = "packet " + std::to_string(expect_) + " of track " + std::to_string(cur_->serial) + " missing";
        if (cur_->dec) cur_->dec->finish();   // decodes what arrived before the gap, then reports the early end
    }
    expect_ = uint16_t(pk.seq + 1);
    switch (pk.type) {
    case COVER: {
        Cover c; if (!decode(pk.payload, c)) { ++bad_packets; return; }
        cur_->covers.push_back(c);
        if (on_cover) on_cover(*cur_, cur_->covers.back());
        return;
    }
    case AUDIO:
        if (cur_->broken) return;
        ++cur_->audio_packets;
        if (keep_frames) cur_->frames.push_back(pk.payload);
        if (cur_->dec) cur_->dec->push(std::move(pk.payload));
        return;
    case TRACK_END:
        cur_->ended = true;
        if (cur_->dec) cur_->dec->finish();
        if (on_track_end) on_track_end(*cur_);
        return;
    default:
        return;   // unknown packet types are skipped (room for later versions)
    }
}

} // namespace lxvoxel::container::io
