// lxvoxel-serve: a live .voxel stream over TCP. Plays a playlist of .voxel files in real time, without a gap between
// the tracks. A listener who joins in the middle gets the stream information, the current track (marked F_CATCHUP,
// TrackInfo::play_from = the sample that is playing now) with its covers and every superframe sent so far, so the
// player decodes up to the live position at once and joins the others there. Afterwards every listener gets the same
// packets at the same time, a few seconds ahead of the playing position (--lead).
#include "container/lx_track.hpp"
#include "container/stream.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#ifdef _WIN32
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#endif

using namespace lxvoxel::container;
using Clock = std::chrono::steady_clock;

static void usage() {
    std::fputs(
        "lxvoxel-serve - live .voxel stream over TCP (gapless playlist in real time)\n"
        "usage: lxvoxel-serve [options] INPUT.voxel [INPUT.voxel ...]\n"
        "  --port N       TCP port (default 7480)\n"
        "  --name TEXT    stream name\n"
        "  --loop         repeat the playlist forever (otherwise the stream ends after the last track)\n"
        "  --lead S       seconds sent ahead of the playing position (default 3)\n"
        "  --quiet        no status lines\n"
        "Listen with: lxvoxel-play tcp://HOST:PORT   or save: lxvoxel-mux -o out.voxel tcp://HOST:PORT\n",
        stderr);
}

namespace {

std::atomic<bool> g_stop{false};
void on_signal(int) { g_stop = true; }

// One listener: its own packet numbering and a sending thread, so a slow listener does not hold up the others.
struct Client {
    intptr_t sock = -1;
    std::mutex mu;
    std::condition_variable cv;
    std::deque<std::vector<uint8_t>> q;
    size_t queued = 0;
    bool closing = false;
    std::atomic<bool> dead{false};
    std::thread th;
    std::unique_ptr<Writer> w;
    std::vector<uint8_t> pending;   // bytes of the packet being built by the Writer

    void start() {
        w = std::make_unique<Writer>([this](const uint8_t* p, size_t n) { pending.insert(pending.end(), p, p + n); return true; });
        th = std::thread([this] {
            for (;;) {
                std::vector<uint8_t> b;
                {
                    std::unique_lock<std::mutex> lk(mu);
                    cv.wait(lk, [&] { return !q.empty() || closing; });
                    if (q.empty()) break;
                    b = std::move(q.front()); q.pop_front(); queued -= b.size();
                }
                if (!io::tcp_send_all(sock, b.data(), b.size())) { dead = true; break; }
            }
            io::tcp_close(sock); sock = -1; dead = true;
        });
    }
    void put(uint8_t type, const std::vector<uint8_t>& payload, uint8_t flags = 0) {
        if (dead) return;
        pending.clear();
        w->put(type, payload, flags);
        std::lock_guard<std::mutex> lk(mu);
        queued += pending.size();
        q.push_back(std::move(pending));
        pending = {};
        if (queued > (64u << 20)) { closing = true; dead = true; }   // 64 MiB behind: the listener is gone
        cv.notify_one();
    }
    void close() {
        { std::lock_guard<std::mutex> lk(mu); closing = true; cv.notify_one(); }
        if (th.joinable()) th.join();
    }
};

struct Item { const Track* t; uint64_t start; uint32_t serial; size_t sent = 0; bool began = false, ended = false; };

} // namespace

static int run(const std::vector<std::string>& args) {
    int port = 7480; double lead_s = 3.0; bool loop = false, quiet = false;
    std::string name;
    std::vector<std::string> inputs;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        auto val = [&](const char* what) -> std::string {
            if (i + 1 >= args.size()) { std::fprintf(stderr, "%s needs a value\n", what); std::exit(2); }
            return args[++i];
        };
        if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (a == "--port") port = std::atoi(val("--port").c_str());
        else if (a == "--name") name = val("--name");
        else if (a == "--loop") loop = true;
        else if (a == "--lead") lead_s = std::max(0.5, std::atof(val("--lead").c_str()));
        else if (a == "--quiet") quiet = true;
        else if (!a.empty() && a[0] == '-') { std::fprintf(stderr, "unknown option %s\n", a.c_str()); usage(); return 2; }
        else inputs.push_back(a);
    }
    if (inputs.empty()) { usage(); return 2; }

    std::vector<File> files;
    std::vector<const Track*> playlist;
    files.reserve(inputs.size());
    for (const auto& in : inputs) {
        std::vector<uint8_t> b; std::string err;
        if (!io::read_file(in, b)) { std::fprintf(stderr, "cannot read %s\n", in.c_str()); return 1; }
        files.emplace_back();
        if (!load_any(b.data(), b.size(), files.back(), err)) { std::fprintf(stderr, "%s: %s\n", in.c_str(), err.c_str()); return 1; }
    }
    for (const auto& f : files) for (const auto& t : f.tracks) {
        if (!t.complete || t.frames.empty() || !t.info.samples) continue;
        if (t.info.sample_rate != 48000) { std::fputs("only 48 kHz tracks can be served\n", stderr); return 1; }
        playlist.push_back(&t);
    }
    if (playlist.empty()) { std::fputs("no complete tracks\n", stderr); return 1; }

    std::string err;
    const intptr_t ls = io::tcp_listen(port, err);
    if (ls < 0) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
    std::signal(SIGINT, on_signal);
#ifndef _WIN32
    std::signal(SIGPIPE, SIG_IGN);
#endif
    if (!quiet) std::fprintf(stderr, "serving %zu track(s) on port %d%s\n", playlist.size(), port, loop ? ", looping" : "");

    StreamInfo si; si.live = true; si.generation = 1; si.name = name;
    const auto si_bytes = encode(si);
    std::vector<std::unique_ptr<Client>> clients;
    std::deque<Item> items;   // tracks from the one playing to the one being sent
    size_t next_index = 0; uint32_t next_serial = 1; uint64_t next_start = 0;
    auto add_item = [&]() -> bool {
        if (next_index >= playlist.size()) { if (!loop) return false; next_index = 0; }
        const Track* t = playlist[next_index++];
        items.push_back({t, next_start, next_serial++});
        next_start += t->info.samples;
        return true;
    };
    add_item();
    bool ended = false;
    const auto t0 = Clock::now();
    const uint64_t lead = uint64_t(lead_s * 48000.0);
    uint32_t announced = 0;

    auto track_info = [](const Item& it, uint64_t play_from) {
        TrackInfo ti = it.t->info; ti.serial = it.serial; ti.play_from = play_from;
        ti.covers = uint8_t(std::min<size_t>(it.t->covers.size(), 255)); ti.packets = uint32_t(it.t->frames.size());
        return encode(ti);
    };
    auto begin_track = [&](Client& c, const Item& it, uint64_t play_from) {
        c.put(TRACK, track_info(it, play_from), play_from ? uint8_t(F_CATCHUP) : uint8_t(0));
        for (size_t k = 0; k < it.t->covers.size() && k < 255; ++k) c.put(COVER, encode(it.t->covers[k]));
    };

    while (!g_stop) {
        // new listeners
        for (;;) {
            const intptr_t s = io::tcp_accept(ls, 10);
            if (s < 0) break;
            auto c = std::make_unique<Client>(); c->sock = s; c->start();
            const uint64_t now = uint64_t(std::chrono::duration<double>(Clock::now() - t0).count() * 48000.0);
            c->put(STREAM, si_bytes);
            bool first = true;
            for (const auto& it : items) {
                if (!it.began) break;
                const uint64_t pf = first && now > it.start ? std::min(now - it.start, it.t->info.samples - 1) : 0;
                begin_track(*c, it, pf);
                first = false;
                for (size_t k = 0; k < it.sent; ++k) c->put(AUDIO, it.t->frames[k]);
                if (it.ended) c->put(TRACK_END, {});
            }
            if (ended) c->put(END, {});
            if (!quiet) std::fprintf(stderr, "listener joined (%zu now)\n", clients.size() + 1);
            clients.push_back(std::move(c));
        }
        // packets that are due
        const uint64_t now = uint64_t(std::chrono::duration<double>(Clock::now() - t0).count() * 48000.0);
        while (!ended) {
            if (items.empty() || items.back().ended) { if (!add_item()) { for (auto& c : clients) c->put(END, {}); ended = true; break; } }
            Item& it = items.back();
            const size_t n = it.t->frames.size();
            const uint64_t due = it.start + uint64_t(double(it.sent) * double(it.t->info.samples) / double(n));
            if (due > now + lead) break;
            if (!it.began) { for (auto& c : clients) begin_track(*c, it, 0); it.began = true; }
            for (auto& c : clients) c->put(AUDIO, it.t->frames[it.sent]);
            if (++it.sent == n) { for (auto& c : clients) c->put(TRACK_END, {}); it.ended = true; }
        }
        // the playing track
        while (items.size() > 1 && items.front().start + items.front().t->info.samples <= now) items.pop_front();
        if (!quiet && !items.empty() && items.front().serial != announced && items.front().start <= now) {
            announced = items.front().serial;
            const std::string* title = items.front().t->info.tag("TITLE");
            const std::string* artist = items.front().t->info.tag("ARTIST");
            std::fprintf(stderr, "now playing %u: %s%s%s (%.1f s)\n", announced, artist ? artist->c_str() : "", artist ? " - " : "",
                         title ? title->c_str() : "(no title)", double(items.front().t->info.samples) / 48000.0);
        }
        // leftovers
        for (size_t i = 0; i < clients.size();) {
            if (clients[i]->dead) { clients[i]->close(); clients.erase(clients.begin() + std::ptrdiff_t(i)); if (!quiet) std::fprintf(stderr, "listener left (%zu now)\n", clients.size()); }
            else ++i;
        }
        if (ended && !items.empty() && items.back().start + items.back().t->info.samples <= now) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    for (auto& c : clients) c->close();
    io::tcp_close(ls);
    return 0;
}

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
    std::vector<std::string> args;
    for (int i = 1; i < argc; ++i) {
        const int n = WideCharToMultiByte(CP_UTF8, 0, argv[i], -1, nullptr, 0, nullptr, nullptr);
        std::string s(size_t(n > 0 ? n - 1 : 0), '\0');
        if (n > 1) WideCharToMultiByte(CP_UTF8, 0, argv[i], -1, s.data(), n, nullptr, nullptr);
        args.push_back(std::move(s));
    }
    return run(args);
}
#else
int main(int argc, char** argv) { return run(std::vector<std::string>(argv + 1, argv + argc)); }
#endif
