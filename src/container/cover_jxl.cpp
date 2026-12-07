// Covers to JPEG XL with libjxl, linked into lxvoxel-enc, lxvoxel-mux and lxvoxel-play when LX-VOXEL is built with
// libjxl (LXVOXEL_LIBJXL); it registers itself at start-up through the hooks of cover.hpp.
// - JPEG: libjxl's lossless JPEG recompression keeps the DCT coefficients, so the file is smaller than the JPEG and
//   the original JPEG can be restored bit for bit.
// - PNG, BMP: decoded by picture_decode.cpp and coded losslessly (modular), 8 or 16 bits, alpha and ICC profile kept.
// - jxl-lossy: the pixels (of a JPEG through its recompressed form) are coded at the given distance.
// - Decoding to RGBA for lxvoxel-play.
#include "container/cover.hpp"

#include <jxl/decode.h>
#include <jxl/encode.h>
#include <jxl/thread_parallel_runner.h>

#include <algorithm>
#include <thread>

namespace lxvoxel::container::img {
namespace {

size_t worker_threads() {
    const unsigned hw = std::thread::hardware_concurrency();
    return hw > 1 ? hw - 1 : 1;   // keep one core free
}

struct Runner {
    void* r = JxlThreadParallelRunnerCreate(nullptr, worker_threads());
    ~Runner() { if (r) JxlThreadParallelRunnerDestroy(r); }
};

bool drain(JxlEncoder* enc, std::vector<uint8_t>& out, size_t guess) {
    out.resize(std::max<size_t>(guess, 4096));
    uint8_t* next = out.data();
    size_t avail = out.size();
    for (;;) {
        const JxlEncoderStatus s = JxlEncoderProcessOutput(enc, &next, &avail);
        if (s == JXL_ENC_SUCCESS) break;
        if (s != JXL_ENC_NEED_MORE_OUTPUT) return false;
        const size_t used = size_t(next - out.data());
        out.resize(out.size() * 2);
        next = out.data() + used;
        avail = out.size() - used;
    }
    out.resize(size_t(next - out.data()));
    return true;
}

bool jpeg_to_jxl(const std::vector<uint8_t>& jpeg, std::vector<uint8_t>& out, std::string& err) {
    out.clear();
    Runner run;
    JxlEncoder* enc = JxlEncoderCreate(nullptr);
    bool ok = enc && run.r
        && JxlEncoderSetParallelRunner(enc, JxlThreadParallelRunner, run.r) == JXL_ENC_SUCCESS
        && JxlEncoderStoreJPEGMetadata(enc, JXL_TRUE) == JXL_ENC_SUCCESS;
    JxlEncoderFrameSettings* fs = ok ? JxlEncoderFrameSettingsCreate(enc, nullptr) : nullptr;
    ok = ok && fs && JxlEncoderFrameSettingsSetOption(fs, JXL_ENC_FRAME_SETTING_EFFORT, 7) == JXL_ENC_SUCCESS
        && JxlEncoderAddJPEGFrame(fs, jpeg.data(), jpeg.size()) == JXL_ENC_SUCCESS;
    if (ok) { JxlEncoderCloseInput(enc); ok = drain(enc, out, jpeg.size()); }
    if (!ok) { out.clear(); err = "libjxl could not recompress the JPEG (unusual JPEG features?)"; }
    if (enc) JxlEncoderDestroy(enc);
    return ok;
}

bool encode_pixels(const Pixels& px, bool lossy, double distance, std::vector<uint8_t>& out, std::string& err) {
    out.clear();
    Runner run;
    JxlEncoder* enc = JxlEncoderCreate(nullptr);
    const bool alpha = px.channels == 2 || px.channels == 4;
    JxlBasicInfo bi; JxlEncoderInitBasicInfo(&bi);
    bi.xsize = px.width; bi.ysize = px.height;
    bi.bits_per_sample = uint32_t(px.bits); bi.exponent_bits_per_sample = 0;
    bi.num_color_channels = px.channels <= 2 ? 1 : 3;
    bi.num_extra_channels = alpha ? 1 : 0;
    bi.alpha_bits = alpha ? uint32_t(px.bits) : 0;
    bi.uses_original_profile = lossy ? JXL_FALSE : JXL_TRUE;
    bool ok = enc && run.r
        && JxlEncoderSetParallelRunner(enc, JxlThreadParallelRunner, run.r) == JXL_ENC_SUCCESS
        && JxlEncoderSetBasicInfo(enc, &bi) == JXL_ENC_SUCCESS;
    if (ok) {
        bool colour = !px.icc.empty() && JxlEncoderSetICCProfile(enc, px.icc.data(), px.icc.size()) == JXL_ENC_SUCCESS;
        if (!colour) {   // no profile, or one libjxl does not take: sRGB
            JxlColorEncoding ce; JxlColorEncodingSetToSRGB(&ce, bi.num_color_channels == 1 ? JXL_TRUE : JXL_FALSE);
            ok = JxlEncoderSetColorEncoding(enc, &ce) == JXL_ENC_SUCCESS;
        }
    }
    JxlEncoderFrameSettings* fs = ok ? JxlEncoderFrameSettingsCreate(enc, nullptr) : nullptr;
    ok = ok && fs && JxlEncoderFrameSettingsSetOption(fs, JXL_ENC_FRAME_SETTING_EFFORT, 7) == JXL_ENC_SUCCESS;
    if (ok) ok = lossy ? JxlEncoderSetFrameDistance(fs, float(distance)) == JXL_ENC_SUCCESS
                       : JxlEncoderSetFrameLossless(fs, JXL_TRUE) == JXL_ENC_SUCCESS;
    const JxlPixelFormat pf{uint32_t(px.channels), px.bits == 16 ? JXL_TYPE_UINT16 : JXL_TYPE_UINT8, JXL_BIG_ENDIAN, 0};
    ok = ok && JxlEncoderAddImageFrame(fs, &pf, px.data.data(), px.data.size()) == JXL_ENC_SUCCESS;
    if (ok) { JxlEncoderCloseInput(enc); ok = drain(enc, out, px.data.size() / 4); }
    if (!ok) { out.clear(); err = "libjxl could not code the picture"; }
    if (enc) JxlEncoderDestroy(enc);
    return ok;
}

// JPEG XL to pixels at its own bit depth (8 or 16) with its colour profile; rgba8 forces 8-bit RGBA.
bool decode_pixels(const uint8_t* p, size_t n, Pixels& px, bool rgba8, std::string& err) {
    px = Pixels{};
    Runner run;
    JxlDecoder* dec = JxlDecoderCreate(nullptr);
    int events = JXL_DEC_BASIC_INFO | JXL_DEC_FULL_IMAGE;
    if (!rgba8) events |= JXL_DEC_COLOR_ENCODING;
    bool ok = dec && run.r
        && JxlDecoderSetParallelRunner(dec, JxlThreadParallelRunner, run.r) == JXL_DEC_SUCCESS
        && JxlDecoderSubscribeEvents(dec, events) == JXL_DEC_SUCCESS
        && JxlDecoderSetInput(dec, p, n) == JXL_DEC_SUCCESS;
    if (ok) JxlDecoderCloseInput(dec);
    JxlPixelFormat pf{4, JXL_TYPE_UINT8, JXL_BIG_ENDIAN, 0};
    bool done = false;
    while (ok && !done) {
        const JxlDecoderStatus s = JxlDecoderProcessInput(dec);
        if (s == JXL_DEC_BASIC_INFO) {
            JxlBasicInfo bi;
            ok = JxlDecoderGetBasicInfo(dec, &bi) == JXL_DEC_SUCCESS && bi.xsize && bi.ysize
                && uint64_t(bi.xsize) * bi.ysize <= (uint64_t(1) << 27);
            if (!ok) break;
            px.width = bi.xsize; px.height = bi.ysize;
            if (rgba8) { px.channels = 4; px.bits = 8; }
            else {
                px.channels = int(bi.num_color_channels) + (bi.alpha_bits ? 1 : 0);
                px.bits = bi.bits_per_sample > 8 ? 16 : 8;
            }
            pf = JxlPixelFormat{uint32_t(px.channels), px.bits == 16 ? JXL_TYPE_UINT16 : JXL_TYPE_UINT8, JXL_BIG_ENDIAN, 0};
        } else if (s == JXL_DEC_COLOR_ENCODING) {
            size_t sz = 0;
            if (JxlDecoderGetICCProfileSize(dec, JXL_COLOR_PROFILE_TARGET_DATA, &sz) == JXL_DEC_SUCCESS && sz) {
                px.icc.resize(sz);
                if (JxlDecoderGetColorAsICCProfile(dec, JXL_COLOR_PROFILE_TARGET_DATA, px.icc.data(), sz) != JXL_DEC_SUCCESS) px.icc.clear();
            }
        } else if (s == JXL_DEC_NEED_IMAGE_OUT_BUFFER) {
            size_t sz = 0;
            ok = JxlDecoderImageOutBufferSize(dec, &pf, &sz) == JXL_DEC_SUCCESS;
            if (ok) { px.data.assign(sz, 0); ok = JxlDecoderSetImageOutBuffer(dec, &pf, px.data.data(), sz) == JXL_DEC_SUCCESS; }
        } else if (s == JXL_DEC_FULL_IMAGE) {
            done = true;   // the first frame is the picture
        } else if (s == JXL_DEC_SUCCESS) {
            done = !px.data.empty(); ok = done;
        } else ok = false;
    }
    if (!ok) { px = Pixels{}; err = "libjxl could not decode the picture"; }
    if (dec) JxlDecoderDestroy(dec);
    return ok;
}

bool convert(const std::vector<uint8_t>& in, Source s, Target t, double distance, std::vector<uint8_t>& out, std::string& err) {
    const bool lossy = t == T_JXL_LOSSY && distance > 0.0;
    Pixels px;
    if (s == SRC_JPEG) {
        if (!jpeg_to_jxl(in, out, err)) return false;
        if (!lossy) return true;
        // a second lossy step on a JPEG is often larger than its lossless recompression: keep the smaller one
        std::vector<uint8_t> recompressed = out;
        if (!decode_pixels(out.data(), out.size(), px, false, err)) return false;
        if (!encode_pixels(px, true, distance, out, err)) return false;
        if (recompressed.size() <= out.size()) out = std::move(recompressed);
        return true;
    } else if (s == SRC_JXL) {   // only called for a lossless JPEG XL and jxl-lossy: never larger than before
        if (!decode_pixels(in.data(), in.size(), px, false, err)) return false;
        if (!encode_pixels(px, lossy, distance, out, err)) return false;
        if (in.size() <= out.size()) out = in;
        return true;
    } else if (s == SRC_PNG) {
        if (!decode_png(in.data(), in.size(), px, err)) return false;
    } else if (s == SRC_BMP) {
        if (!decode_bmp(in.data(), in.size(), px, err)) return false;
    } else { err = "unknown picture format"; return false; }
    return encode_pixels(px, lossy, distance, out, err);
}

bool decode_rgba(const uint8_t* p, size_t n, uint32_t& w, uint32_t& h, std::vector<uint8_t>& rgba, std::string& err) {
    Pixels px;
    if (!decode_pixels(p, n, px, true, err)) return false;
    w = px.width; h = px.height; rgba = std::move(px.data);
    return true;
}

const bool registered = (to_jxl_hook() = &convert, decode_jxl_hook() = &decode_rgba, true);

} // namespace
} // namespace lxvoxel::container::img
