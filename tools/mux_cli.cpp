// lxvoxel-mux: joins .voxel files into one .voxel (album, playlist) without a gap, edits tags and covers, and takes
// single tracks out again. Nothing is re-encoded: the LX superframes are copied as they are.
#include "container/cover.hpp"
#include "container/lx_track.hpp"
#include "container/stream.hpp"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#ifdef _WIN32
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#  include <shellapi.h>
#endif

using namespace lxvoxel::container;

static void usage() {
    std::fputs(
        "lxvoxel-mux - joins LX-VOXEL files into one .voxel without a gap (album, playlist)\n"
        "usage: lxvoxel-mux -o OUT.voxel [options] INPUT [input options] [INPUT [input options] ...]\n"
        "  INPUT              a .voxel file (every track in it; files from before v0.65 are one track)\n"
        "  -o FILE            output .voxel; \"-\" writes to stdout\n"
        "  --name TEXT        album or playlist name of the whole file\n"
        "  --cover-as FMT     jxl-lossless (default) or jxl-lossy. Covers are JPEG XL only: a new JPEG cover is\n"
        "                     recompressed without loss, PNG and BMP are coded losslessly, JPEG XL stays as it\n"
        "                     is. jxl-lossy also codes the covers already in the inputs again, unless lossy.\n"
        "  --jxl-distance D   distance for jxl-lossy (default 1.0; 0 = lossless)\n"
        "  --album-cover FILE the same cover for every track that has none (or all with --replace-covers)\n"
        "  --replace-covers   --album-cover replaces the covers of every track\n"
        "input options (for the INPUT before them):\n"
        "  --track N          only track N of this input (1 = first)\n"
        "  --cover FILE       cover picture: JPEG, PNG, BMP or JPEG XL (stored as JPEG XL); replaces the covers\n"
        "                     of this input; can be given several times\n"
        "  --cover-type N     picture type of the next --cover (3 front, 4 back, 6 media, 0 other)\n"
        "  --no-cover         drop the covers of this input\n"
        "  --tag KEY=VALUE    set a tag (TITLE, ARTIST, ALBUM, TRACKNUMBER, ...); an empty VALUE removes it\n"
        "Tracks follow each other without a gap: a player plays exactly the samples of every track, one after the\n"
        "other. Taking one track out: lxvoxel-mux -o one.voxel album.voxel --track 3\n",
        stderr);
}

struct In {
    std::string path;
    int track = 0;
    std::vector<std::pair<std::string, int>> covers;
    std::vector<std::pair<std::string, std::string>> tags;
    bool no_cover = false;
};

static bool load_cover(const std::string& path, int type, bool first, img::Target target, double dist, Cover& c) {
    std::vector<uint8_t> b; std::string err;
    if (!io::read_file(path, b)) { std::fprintf(stderr, "cannot read %s\n", path.c_str()); return false; }
    if (!img::to_jxl(b, target, dist, c, err)) { std::fprintf(stderr, "%s: %s\n", path.c_str(), err.c_str()); return false; }
    c.picture_type = uint8_t(type >= 0 ? type : (first ? 3 : 0));
    return true;
}

static void set_tag(std::vector<Tag>& tags, std::string key, const std::string& value) {
    for (auto& ch : key) ch = char(std::toupper(static_cast<unsigned char>(ch)));
    for (size_t i = 0; i < tags.size();) { if (tags[i].key == key) tags.erase(tags.begin() + std::ptrdiff_t(i)); else ++i; }
    if (!value.empty()) tags.push_back({key, value});
}

static int run(const std::vector<std::string>& args) {
    std::string out_path, name, album_cover;
    bool replace_covers = false;
    img::Target target = img::T_JXL_LOSSLESS;
    double jxl_dist = 1.0;
    std::vector<In> ins;
    int next_type = -1;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& a = args[i];
        auto val = [&](const char* what) -> std::string {
            if (i + 1 >= args.size()) { std::fprintf(stderr, "%s needs a value\n", what); std::exit(2); }
            return args[++i];
        };
        auto need_input = [&](const char* what) {
            if (ins.empty()) { std::fprintf(stderr, "%s belongs after an input\n", what); std::exit(2); }
        };
        if (a == "-h" || a == "--help") { usage(); return 0; }
        else if (a == "-o") out_path = val("-o");
        else if (a == "--name") name = val("--name");
        else if (a == "--cover-as") { if (!img::parse_target(val("--cover-as"), target)) { std::fputs("--cover-as: unknown format\n", stderr); return 2; } }
        else if (a == "--jxl-distance") jxl_dist = std::atof(val("--jxl-distance").c_str());
        else if (a == "--album-cover") album_cover = val("--album-cover");
        else if (a == "--replace-covers") replace_covers = true;
        else if (a == "--cover-type") next_type = std::atoi(val("--cover-type").c_str());
        else if (a == "--track") { need_input("--track"); ins.back().track = std::atoi(val("--track").c_str()); }
        else if (a == "--cover") { need_input("--cover"); ins.back().covers.emplace_back(val("--cover"), next_type); next_type = -1; }
        else if (a == "--no-cover") { need_input("--no-cover"); ins.back().no_cover = true; }
        else if (a == "--tag") {
            need_input("--tag");
            const std::string kv = val("--tag"); const size_t eq = kv.find('=');
            if (eq == std::string::npos || eq == 0) { std::fputs("--tag needs KEY=VALUE\n", stderr); return 2; }
            ins.back().tags.emplace_back(kv.substr(0, eq), kv.substr(eq + 1));
        }
        else if (!a.empty() && a[0] == '-' && a != "-") { std::fprintf(stderr, "unknown option %s\n", a.c_str()); usage(); return 2; }
        else { In x; x.path = a; ins.push_back(x); }
    }
    if (out_path.empty() || ins.empty()) { usage(); return 2; }
    if (target == img::T_JXL_LOSSY && jxl_dist <= 0.0) target = img::T_JXL_LOSSLESS;

    Cover album;
    const bool have_album = !album_cover.empty();
    if (have_album && !load_cover(album_cover, 3, true, target, jxl_dist, album)) return 1;

    File out;
    out.stream.name = name;
    for (const auto& in : ins) {
        std::vector<uint8_t> bytes;
        if (!io::read_file(in.path, bytes)) { std::fprintf(stderr, "cannot read %s\n", in.path.c_str()); return 1; }
        File f; std::string err;
        if (!load_any(bytes.data(), bytes.size(), f, err)) { std::fprintf(stderr, "%s: %s\n", in.path.c_str(), err.c_str()); return 1; }
        if (in.track > 0 && size_t(in.track) > f.tracks.size()) { std::fprintf(stderr, "%s has %zu track(s)\n", in.path.c_str(), f.tracks.size()); return 1; }
        for (size_t k = 0; k < f.tracks.size(); ++k) {
            if (in.track > 0 && k + 1 != size_t(in.track)) continue;
            Track& t = f.tracks[k];
            if (!t.complete) { std::fprintf(stderr, "%s: track %zu is incomplete, skipped\n", in.path.c_str(), k + 1); continue; }
            t.info.play_from = 0;
            if (in.no_cover || !in.covers.empty()) t.covers.clear();
            for (const auto& c : in.covers) { Cover x; if (!load_cover(c.first, c.second, t.covers.empty(), target, jxl_dist, x)) return 1; t.covers.push_back(std::move(x)); }
            if (have_album && (replace_covers || t.covers.empty()) && !in.no_cover && in.covers.empty()) { t.covers.clear(); t.covers.push_back(album); }
            for (const auto& kv : in.tags) set_tag(t.info.tags, kv.first, kv.second);
            if (t.covers.size() > 255) t.covers.resize(255);
            out.tracks.push_back(std::move(t));
        }
    }
    if (out.tracks.empty()) { std::fputs("no tracks\n", stderr); return 1; }

    // jxl-lossy: the covers already in the inputs too, once per distinct picture
    std::vector<Cover> done;
    std::vector<std::vector<uint8_t>> originals;
    if (target == img::T_JXL_LOSSY) {
        for (auto& t : out.tracks) for (auto& c : t.covers) {
            Cover o; bool found = false;
            for (size_t d = 0; d < originals.size(); ++d)
                if (originals[d] == c.data) { o = done[d]; o.picture_type = c.picture_type; o.description = c.description; found = true; break; }
            if (!found) {
                std::string err;
                if (!img::to_jxl(c.data, target, jxl_dist, o, err)) { std::fprintf(stderr, "cover conversion: %s\n", err.c_str()); return 1; }
                originals.push_back(c.data); done.push_back(o);
            }
            o.picture_type = c.picture_type; o.description = c.description;
            c = std::move(o);
        }
    }

    uint64_t total = 0, audio = 0, cover_bytes = 0;
    for (size_t i = 0; i < out.tracks.size(); ++i) {
        Track& t = out.tracks[i];
        t.info.serial = uint32_t(i + 1);
        for (size_t k = 0; k < t.covers.size(); ++k) { t.covers[k].index = uint8_t(k); cover_bytes += t.covers[k].data.size(); }
        total += t.info.samples;
        for (const auto& fr : t.frames) audio += fr.size();
        const std::string* title = t.info.tag("TITLE");
        std::fprintf(stderr, "track %zu: %s, %.3f s, %u superframes", i + 1, title ? title->c_str() : "(no title)",
                     double(t.info.samples) / t.info.sample_rate, uint32_t(t.frames.size()));
        for (const auto& c : t.covers)
            std::fprintf(stderr, ", cover JPEG XL %s %ux%u %zu bytes", compression_name(c.compression), c.width, c.height, c.data.size());
        std::fputc('\n', stderr);
    }
    const std::vector<uint8_t> bytes = write(out);
    bool ok;
    if (out_path == "-") { io::set_binary_stdio(); ok = std::fwrite(bytes.data(), 1, bytes.size(), stdout) == bytes.size(); std::fflush(stdout); }
    else ok = io::write_file(out_path, bytes);
    if (!ok) { std::fprintf(stderr, "cannot write %s\n", out_path.c_str()); return 1; }
    const uint32_t rate = out.tracks.front().info.sample_rate;
    std::fprintf(stderr, "%zu track(s), %.3f s, %zu bytes (superframes %llu, covers %llu, the rest %.2f %%: LX header, INF and stereo side data, tags, packet headers)\n", out.tracks.size(),
                 double(total) / rate, bytes.size(), (unsigned long long)audio, (unsigned long long)cover_bytes,
                 bytes.empty() ? 0.0 : 100.0 * double(bytes.size() - audio - cover_bytes) / double(bytes.size()));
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
