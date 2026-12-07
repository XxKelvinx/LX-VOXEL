// lxvoxel-play: plays a .voxel file, pipe or live stream (tcp://host:port) without a gap between tracks, while it
// arrives. Every track is decoded while its packets come in; playback starts as soon as the first samples are final.
// The window shows the cover (JPEG XL, through the linked libjxl, or through Windows Imaging Component when LX-VOXEL
// is built without libjxl), the tags and the position. Windows only (waveOut, WIC, GDI).
//
// Keys: space pause, N or right arrow next track, Q or Esc quit.
// --pcm-out FILE|- writes the played samples (float32 stereo) instead of the sound card, as fast as possible: the
// tests use it to check the gapless joins.
#include "container/cover.hpp"
#include "container/lx_track.hpp"
#include "container/stream.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#ifndef NOMINMAX
#  define NOMINMAX
#endif
#include <windows.h>
#include <mmsystem.h>
#include <mmreg.h>
#include <shlwapi.h>
#include <wincodec.h>

using namespace lxvoxel::container;

namespace {

void usage() {
    std::fputs(
        "lxvoxel-play - plays .voxel files and live streams without a gap\n"
        "usage: lxvoxel-play [options] INPUT\n"
        "  INPUT            a .voxel file, \"-\" (stdin) or tcp://HOST:PORT (lxvoxel-serve)\n"
        "  --track N        start with track N\n"
        "  --no-window      console only\n"
        "  --quiet          no status lines\n"
        "  --pcm-out FILE   write the played samples as float32 stereo (\"-\" = stdout) instead of playing them;\n"
        "                   with --window the window opens as well and stays until it is closed\n"
        "keys (window): space pause, N or right arrow next track, Q or Esc quit\n",
        stderr);
}

std::wstring widen(const std::string& s) {
    if (s.empty()) return {};
    const int n = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), int(s.size()), nullptr, 0);
    std::wstring w(size_t(n), L'\0'); MultiByteToWideChar(CP_UTF8, 0, s.c_str(), int(s.size()), w.data(), n);
    return w;
}
std::string tag_or(const TrackInfo& t, const char* key, const char* dflt = "") { const std::string* v = t.tag(key); return v ? *v : dflt; }
std::string mmss(double s) { char b[32]; const int t = int(s); std::snprintf(b, sizeof b, "%d:%02d", t / 60, t % 60); return b; }

// ---------------------------------------------------------------- shared state
struct Player {
    std::mutex mu;
    io::Demux demux;
    bool src_eof = false;
    std::string src_error;
    std::shared_ptr<io::TrackState> cur;   // track being played
    uint64_t pos = 0;                      // samples of cur handed to the output
    uint32_t number = 0;                   // tracks started
    uint32_t start_track = 1;
    bool finished = false;
    bool skipping = false;                 // the rest of cur is skipped
    std::atomic<bool> quit{false}, paused{false}, skip{false};
    bool quiet = false;
    HWND hwnd = nullptr;
} P;

void announce(const io::TrackState& t) {
    if (P.quiet) return;
    const std::string title = tag_or(t.info, "TITLE", "(no title)"), artist = tag_or(t.info, "ARTIST");
    const std::string live = t.catchup ? "  (live, joined at " + mmss(double(t.info.play_from) / t.info.sample_rate) + ")" : std::string();
    std::fprintf(stderr, "> %u: %s%s%s  %s%s\n", t.serial, artist.c_str(), artist.empty() ? "" : " - ", title.c_str(),
                 mmss(double(t.info.samples) / t.info.sample_rate).c_str(), live.c_str());
}

// The next track after `after` (nullptr: the first one). Caller holds P.mu.
std::shared_ptr<io::TrackState> next_track(const io::TrackState* after) {
    bool seen = after == nullptr;
    for (auto& t : P.demux.tracks) {
        if (seen) return t;
        if (t.get() == after) seen = true;
    }
    return nullptr;
}

// Fills up to n frames of interleaved stereo. Returns the frames written; 0 = nothing ready yet (or the end).
// The next track follows on the very next sample, so tracks join without a gap.
size_t fill(float* out, size_t n) {
    size_t got = 0;
    std::lock_guard<std::mutex> lk(P.mu);
    while (got < n && !P.finished) {
        if (P.skip.exchange(false) && P.cur) P.skipping = true;
        if (P.cur && !P.skipping && P.cur->dec) {
            const auto& d = P.cur->dec;
            uint64_t end = P.cur->info.samples;
            if (d->done()) end = std::min(end, d->ready());   // a damaged or cut track ends where its samples end
            if (P.pos < end) {
                const uint64_t ready = std::min(d->ready(), end);
                if (ready <= P.pos) break;                     // still decoding: wait
                const size_t k = size_t(std::min<uint64_t>(ready - P.pos, n - got));
                std::memcpy(out + 2 * got, d->pcm() + 2 * P.pos, k * 2 * sizeof(float));
                got += k; P.pos += k;
                continue;
            }
            if (!d->done() && P.pos < P.cur->info.samples) break;
        }
        // the current track is over (or skipped, or has no decoder): on to the next one
        auto nx = next_track(P.cur.get());
        if (!nx) {
            if (P.src_eof || P.demux.ended) { P.finished = true; P.demux.tracks.clear(); P.cur.reset(); }
            break;   // live: the next track has not arrived yet
        }
        if (P.cur) {   // the played track is no longer needed
            if (P.cur->dec && !P.cur->dec->done()) P.cur->dec->abort();
            auto& q = P.demux.tracks;
            for (auto it = q.begin(); it != q.end(); ++it) if (it->get() == P.cur.get()) { q.erase(it); break; }
        }
        P.cur = nx; P.skipping = false; ++P.number;
        P.pos = nx->catchup ? std::min(nx->info.play_from, nx->info.samples) : 0;
        if (P.number < P.start_track) { P.skipping = true; continue; }
        announce(*nx);
        if (P.hwnd) PostMessageW(P.hwnd, WM_APP + 1, 0, 0);
    }
    return got;
}

// ---------------------------------------------------------------- source
void reader(std::string spec) {
    std::string err;
    auto src = io::open_source(spec, err);
    if (!src) { std::lock_guard<std::mutex> lk(P.mu); P.src_error = err; P.src_eof = true; return; }
    const bool live = spec.rfind("tcp://", 0) == 0;
    std::vector<uint8_t> buf(1 << 16);
    while (!P.quit) {
        if (!live) {   // a file is read only two tracks ahead of the playing one (memory)
            for (;;) {
                {
                    std::lock_guard<std::mutex> lk(P.mu);
                    size_t ahead = 0; bool past = P.cur == nullptr;
                    for (auto& t : P.demux.tracks) { if (past) ++ahead; if (t == P.cur) past = true; }
                    if (ahead < 3 || P.quit) break;
                }
                std::this_thread::sleep_for(std::chrono::milliseconds(20));
            }
        }
        const size_t n = src->read(buf.data(), buf.size());
        if (!n) break;
        std::lock_guard<std::mutex> lk(P.mu);
        P.demux.feed(buf.data(), n);
    }
    std::lock_guard<std::mutex> lk(P.mu);
    P.demux.eof(); P.src_eof = true;
}

// ---------------------------------------------------------------- output
void play_waveout() {
    WAVEFORMATEX wf{}; wf.wFormatTag = WAVE_FORMAT_IEEE_FLOAT; wf.nChannels = 2; wf.nSamplesPerSec = 48000;
    wf.wBitsPerSample = 32; wf.nBlockAlign = 8; wf.nAvgBytesPerSec = 48000 * 8;
    HANDLE ev = CreateEventW(nullptr, FALSE, FALSE, nullptr);
    HWAVEOUT wo = nullptr;
    if (waveOutOpen(&wo, WAVE_MAPPER, &wf, DWORD_PTR(ev), 0, CALLBACK_EVENT) != MMSYSERR_NOERROR) {
        std::fputs("cannot open the sound output\n", stderr); P.quit = true; return;
    }
    constexpr int NB = 8; constexpr size_t FR = 1024;   // 8 x 21 ms
    std::vector<std::vector<float>> bufs(NB, std::vector<float>(FR * 2));
    WAVEHDR hdr[NB]{};
    bool busy[NB]{};
    bool was_paused = false;
    while (!P.quit) {
        if (P.paused != was_paused) { was_paused = P.paused; if (was_paused) waveOutPause(wo); else waveOutRestart(wo); }
        bool any_busy = false;
        for (int b = 0; b < NB; ++b) {
            if (busy[b] && (hdr[b].dwFlags & WHDR_DONE)) { waveOutUnprepareHeader(wo, &hdr[b], sizeof(WAVEHDR)); busy[b] = false; }
            if (!busy[b] && !P.paused) {
                const size_t n = fill(bufs[b].data(), FR);
                if (n) {
                    hdr[b] = WAVEHDR{}; hdr[b].lpData = reinterpret_cast<LPSTR>(bufs[b].data()); hdr[b].dwBufferLength = DWORD(n * 8);
                    waveOutPrepareHeader(wo, &hdr[b], sizeof(WAVEHDR)); waveOutWrite(wo, &hdr[b], sizeof(WAVEHDR)); busy[b] = true;
                }
            }
            any_busy = any_busy || busy[b];
        }
        bool fin; { std::lock_guard<std::mutex> lk(P.mu); fin = P.finished; }
        if (fin && !any_busy) break;
        WaitForSingleObject(ev, 10);
    }
    waveOutReset(wo);
    for (int b = 0; b < NB; ++b) if (busy[b]) waveOutUnprepareHeader(wo, &hdr[b], sizeof(WAVEHDR));
    waveOutClose(wo); CloseHandle(ev);
    P.quit = true;
    if (P.hwnd) PostMessageW(P.hwnd, WM_CLOSE, 0, 0);
}

int play_to_pcm(const std::string& path) {
    FILE* f = nullptr;
    if (path == "-") { io::set_binary_stdio(); f = stdout; }
    else f = _wfopen(widen(path).c_str(), L"wb");
    if (!f) { std::fprintf(stderr, "cannot write %s\n", path.c_str()); return 1; }
    std::vector<float> buf(4096 * 2);
    uint64_t total = 0;
    for (;;) {
        const size_t n = fill(buf.data(), 4096);
        if (n) { std::fwrite(buf.data(), sizeof(float), n * 2, f); total += n; continue; }
        { std::lock_guard<std::mutex> lk(P.mu); if (P.finished) break; }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    if (f != stdout) std::fclose(f); else std::fflush(f);
    if (!P.quiet) std::fprintf(stderr, "%llu samples played\n", (unsigned long long)total);
    return 0;
}

// ---------------------------------------------------------------- window
struct Picture { uint32_t w = 0, h = 0; std::vector<uint8_t> bgra; std::wstring note; };
IWICImagingFactory* g_wic = nullptr;

bool decode_cover(const Cover& c, Picture& pic) {
    pic = Picture{};
    if (img::decode_jxl_hook()) {   // libjxl linked in (LXVOXEL_LIBJXL)
        std::vector<uint8_t> rgba; uint32_t w = 0, h = 0; std::string err;
        if (!img::decode_jxl_hook()(c.data.data(), c.data.size(), w, h, rgba, err)) return false;
        pic.w = w; pic.h = h; pic.bgra.resize(size_t(w) * h * 4);
        for (size_t i = 0; i < size_t(w) * h; ++i) {   // to premultiplied BGRA
            const uint8_t* s = &rgba[4 * i]; uint8_t* d = &pic.bgra[4 * i]; const unsigned a = s[3];
            d[0] = uint8_t(s[2] * a / 255); d[1] = uint8_t(s[1] * a / 255); d[2] = uint8_t(s[0] * a / 255); d[3] = uint8_t(a);
        }
        return true;
    }
    if (!g_wic) return false;
    IStream* st = SHCreateMemStream(c.data.data(), UINT(c.data.size()));
    if (!st) return false;
    IWICBitmapDecoder* dec = nullptr; IWICBitmapFrameDecode* fr = nullptr; IWICFormatConverter* cv = nullptr;
    bool ok = SUCCEEDED(g_wic->CreateDecoderFromStream(st, nullptr, WICDecodeMetadataCacheOnDemand, &dec))
        && SUCCEEDED(dec->GetFrame(0, &fr)) && SUCCEEDED(g_wic->CreateFormatConverter(&cv))
        && SUCCEEDED(cv->Initialize(fr, GUID_WICPixelFormat32bppPBGRA, WICBitmapDitherTypeNone, nullptr, 0.0, WICBitmapPaletteTypeCustom));
    UINT w = 0, h = 0;
    if (ok) ok = SUCCEEDED(cv->GetSize(&w, &h)) && w && h;
    if (ok) { pic.w = w; pic.h = h; pic.bgra.resize(size_t(w) * h * 4); ok = SUCCEEDED(cv->CopyPixels(nullptr, w * 4, UINT(pic.bgra.size()), pic.bgra.data())); }
    if (cv) cv->Release(); if (fr) fr->Release(); if (dec) dec->Release(); st->Release();
    return ok;
}

struct View {
    uint32_t serial = 0;
    Picture pic;
    std::wstring title, line2, info;
    double total = 0;
    size_t covers_seen = 0;
} V;

void refresh_view() {
    std::shared_ptr<io::TrackState> t;
    std::vector<Cover> covers;
    { std::lock_guard<std::mutex> lk(P.mu); t = P.cur; if (t) covers = t->covers; }
    if (!t) return;
    if (t->serial == V.serial && covers.size() == V.covers_seen) return;
    V.serial = t->serial; V.covers_seen = covers.size();
    V.title = widen(tag_or(t->info, "TITLE", "(no title)"));
    std::string l2 = tag_or(t->info, "ARTIST"); const std::string al = tag_or(t->info, "ALBUM");
    if (!al.empty()) l2 += (l2.empty() ? "" : "  \xe2\x80\x93  ") + al;
    V.line2 = widen(l2);
    V.total = double(t->info.samples) / t->info.sample_rate;
    const Cover* best = nullptr;
    for (const auto& c : covers) if (c.picture_type == 3) { best = &c; break; }
    if (!best && !covers.empty()) best = &covers.front();
    V.pic = Picture{};
    char buf[160] = "no cover";
    if (best) {
        std::snprintf(buf, sizeof buf, "cover JPEG XL %s %ux%u, %zu bytes", compression_name(best->compression),
                      best->width, best->height, best->data.size());
        if (!decode_cover(*best, V.pic)) V.pic.note = img::decode_jxl_hook() ? L"cover not readable" : L"JPEG XL: no WIC decoder installed (Microsoft Store: JPEG XL Image Extension)";
    }
    V.info = widen(buf) + L"   ·   " + std::to_wstring(t->info.bitrate / 1000) + L" kbit/s";
}

LRESULT CALLBACK wndproc(HWND h, UINT m, WPARAM wp, LPARAM lp) {
    switch (m) {
    case WM_APP + 1: refresh_view(); InvalidateRect(h, nullptr, FALSE); return 0;
    case WM_TIMER: refresh_view(); InvalidateRect(h, nullptr, FALSE); return 0;
    case WM_KEYDOWN:
        if (wp == VK_SPACE) P.paused = !P.paused;
        else if (wp == 'N' || wp == VK_RIGHT) P.skip = true;
        else if (wp == 'Q' || wp == VK_ESCAPE) { P.quit = true; DestroyWindow(h); }
        InvalidateRect(h, nullptr, FALSE);
        return 0;
    case WM_ERASEBKGND: return 1;
    case WM_PAINT: {
        PAINTSTRUCT ps; HDC dc = BeginPaint(h, &ps);
        RECT rc; GetClientRect(h, &rc);
        const int W = rc.right, H = rc.bottom;
        HDC mem = CreateCompatibleDC(dc); HBITMAP bm = CreateCompatibleBitmap(dc, W, H); HGDIOBJ old = SelectObject(mem, bm);
        HBRUSH bg = CreateSolidBrush(RGB(18, 16, 26)); FillRect(mem, &rc, bg); DeleteObject(bg);
        const int pad = 16, side = std::max(10, std::min(W - 2 * pad, H - 150));
        RECT art{pad + (W - 2 * pad - side) / 2, pad, 0, 0}; art.right = art.left + side; art.bottom = art.top + side;
        if (!V.pic.bgra.empty()) {
            const double s = std::min(double(side) / V.pic.w, double(side) / V.pic.h);
            const int dw = std::max(1, int(V.pic.w * s)), dh = std::max(1, int(V.pic.h * s));
            BITMAPINFO bi{}; bi.bmiHeader.biSize = sizeof(bi.bmiHeader); bi.bmiHeader.biWidth = LONG(V.pic.w); bi.bmiHeader.biHeight = -LONG(V.pic.h);
            bi.bmiHeader.biPlanes = 1; bi.bmiHeader.biBitCount = 32; bi.bmiHeader.biCompression = BI_RGB;
            SetStretchBltMode(mem, HALFTONE); SetBrushOrgEx(mem, 0, 0, nullptr);
            StretchDIBits(mem, art.left + (side - dw) / 2, art.top + (side - dh) / 2, dw, dh, 0, 0, LONG(V.pic.w), LONG(V.pic.h),
                          V.pic.bgra.data(), &bi, DIB_RGB_COLORS, SRCCOPY);
        } else {
            HBRUSH b2 = CreateSolidBrush(RGB(40, 34, 60)); FillRect(mem, &art, b2); DeleteObject(b2);
            SetBkMode(mem, TRANSPARENT); SetTextColor(mem, RGB(150, 140, 190));
            const std::wstring note = V.pic.note.empty() ? L"♫" : V.pic.note;
            DrawTextW(mem, note.c_str(), -1, &art, DT_CENTER | DT_VCENTER | DT_WORDBREAK);
        }
        SetBkMode(mem, TRANSPARENT);
        HFONT f1 = CreateFontW(-20, 0, 0, 0, FW_SEMIBOLD, 0, 0, 0, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
        HFONT f2 = CreateFontW(-14, 0, 0, 0, FW_NORMAL, 0, 0, 0, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
        HGDIOBJ of = SelectObject(mem, f1);
        RECT r{pad, art.bottom + 12, W - pad, art.bottom + 40};
        SetTextColor(mem, RGB(240, 236, 255)); DrawTextW(mem, V.title.c_str(), -1, &r, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS);
        SelectObject(mem, f2);
        r.top += 30; r.bottom += 30; SetTextColor(mem, RGB(180, 170, 210)); DrawTextW(mem, V.line2.c_str(), -1, &r, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS);
        uint64_t pos = 0; bool live = false;
        { std::lock_guard<std::mutex> lk(P.mu); if (P.cur) { pos = std::min(P.pos, P.cur->info.samples); live = P.demux.stream.live; } }
        const double t = double(pos) / 48000.0;
        RECT bar{pad, r.bottom + 14, W - pad, r.bottom + 18};
        HBRUSH bb = CreateSolidBrush(RGB(50, 44, 70)); FillRect(mem, &bar, bb); DeleteObject(bb);
        if (V.total > 0) { RECT fb = bar; fb.right = bar.left + LONG((bar.right - bar.left) * std::min(1.0, t / V.total)); HBRUSH vb = CreateSolidBrush(RGB(150, 90, 255)); FillRect(mem, &fb, vb); DeleteObject(vb); }
        RECT tr{pad, bar.bottom + 6, W - pad, bar.bottom + 26};
        const std::wstring ts = widen(mmss(t) + " / " + mmss(V.total)) + (P.paused ? L"   paused" : L"") + (live ? L"   live" : L"");
        SetTextColor(mem, RGB(180, 170, 210)); DrawTextW(mem, ts.c_str(), -1, &tr, DT_LEFT | DT_SINGLELINE);
        RECT ir{pad, tr.bottom + 2, W - pad, tr.bottom + 22};
        SetTextColor(mem, RGB(110, 100, 140)); DrawTextW(mem, V.info.c_str(), -1, &ir, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS);
        SelectObject(mem, of); DeleteObject(f1); DeleteObject(f2);
        BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
        SelectObject(mem, old); DeleteObject(bm); DeleteDC(mem);
        EndPaint(h, &ps);
        return 0;
    }
    case WM_DESTROY: P.quit = true; PostQuitMessage(0); return 0;
    }
    return DefWindowProcW(h, m, wp, lp);
}

int run_window(const std::wstring& caption) {
    CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
    CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&g_wic));
    WNDCLASSW wc{}; wc.lpfnWndProc = wndproc; wc.hInstance = GetModuleHandleW(nullptr); wc.lpszClassName = L"lxvoxel-play";
    wc.hCursor = LoadCursor(nullptr, IDC_ARROW); wc.hIcon = LoadIcon(nullptr, IDI_APPLICATION);
    RegisterClassW(&wc);
    RECT r{0, 0, 440, 600}; AdjustWindowRect(&r, WS_OVERLAPPEDWINDOW, FALSE);
    P.hwnd = CreateWindowW(wc.lpszClassName, caption.c_str(), WS_OVERLAPPEDWINDOW | WS_VISIBLE, CW_USEDEFAULT, CW_USEDEFAULT,
                           r.right - r.left, r.bottom - r.top, nullptr, nullptr, wc.hInstance, nullptr);
    SetTimer(P.hwnd, 1, 200, nullptr);
    MSG msg;
    while (GetMessageW(&msg, nullptr, 0, 0) > 0) { TranslateMessage(&msg); DispatchMessageW(&msg); }
    P.hwnd = nullptr;
    if (g_wic) g_wic->Release();
    CoUninitialize();
    return 0;
}

int run(const std::vector<std::string>& args) {
    std::string input, pcm_out;
    bool window = true, window_forced = false;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        auto val = [&](const char* what) -> std::string {
            if (i + 1 >= args.size()) { std::fprintf(stderr, "%s needs a value\n", what); std::exit(2); }
            return args[++i];
        };
        if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (a == "--track") P.start_track = uint32_t(std::max(1, std::atoi(val("--track").c_str())));
        else if (a == "--no-window") window = false;
        else if (a == "--quiet") P.quiet = true;
        else if (a == "--pcm-out") pcm_out = val("--pcm-out");
        else if (a == "--window") window_forced = true;
        else if (!a.empty() && a[0] == '-' && a != "-") { std::fprintf(stderr, "unknown option %s\n", a.c_str()); usage(); return 2; }
        else input = a;
    }
    if (input.empty()) { usage(); return 2; }
    SetConsoleOutputCP(CP_UTF8);
    P.demux.on_stream = [](const StreamInfo& s) { if (!P.quiet && !s.name.empty()) std::fprintf(stderr, "%s%s\n", s.live ? "live: " : "", s.name.c_str()); };
    std::thread rd(reader, input);
    int rc = 0;
    if (!pcm_out.empty() && window_forced) {   // test aid: the window stays open after the samples are written
        std::thread pc([&] { rc = play_to_pcm(pcm_out); if (P.hwnd) PostMessageW(P.hwnd, WM_APP + 1, 0, 0); });
        run_window(L"LX-VOXEL – " + widen(input));
        pc.join();
    }
    else if (!pcm_out.empty()) rc = play_to_pcm(pcm_out);
    else {
        std::thread au(play_waveout);
        if (window) run_window(L"LX-VOXEL – " + widen(input));
        else au.join();
        P.quit = true;
        if (au.joinable()) au.join();
    }
    P.quit = true;
    {
        std::lock_guard<std::mutex> lk(P.mu);
        if (!P.src_error.empty()) { std::fprintf(stderr, "%s\n", P.src_error.c_str()); rc = 1; }
        for (auto& t : P.demux.tracks) if (t->dec && !t->dec->done()) t->dec->abort();
    }
    // a live source blocks in recv(): the process ends without waiting for it
    if (input.rfind("tcp://", 0) == 0) { rd.detach(); std::fflush(stderr); std::_Exit(rc); }
    rd.join();
    { std::lock_guard<std::mutex> lk(P.mu); P.cur.reset(); P.demux.tracks.clear(); }
    return rc;
}

} // namespace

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
