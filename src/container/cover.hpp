// Cover pictures of the .voxel container. The container stores JPEG XL only: a JPEG becomes JPEG XL through
// libjxl's lossless JPEG recompression, PNG and BMP are decoded here and coded as lossless JPEG XL, and a JPEG XL
// picture is stored as it is. Encoding (and the JPEG XL decoder lxvoxel-play uses) lives in cover_jxl.cpp, which is
// linked only into programs built with libjxl (LXVOXEL_LIBJXL); it registers itself through the hooks below.
#pragma once
#include "container/container.hpp"

#include <string>
#include <vector>

namespace lxvoxel::container::img {

enum Source : int { SRC_UNKNOWN = 0, SRC_JPEG, SRC_PNG, SRC_JXL, SRC_BMP };
Source detect(const uint8_t* p, size_t n);
const char* source_name(Source s);

// JPEG XL: size and lossless/lossy from the header. Lossless when the image is not XYB-encoded (libjxl distance 0,
// or a recompressed JPEG). COMP_UNKNOWN if the header is beyond this small parser (unusual extra channels).
bool jxl_info(const uint8_t* p, size_t n, uint32_t& w, uint32_t& h, uint8_t& compression);

// Decoded pixels: 1 gray, 2 gray + alpha, 3 RGB, 4 RGBA (straight alpha); 8 bits, or 16 bits big-endian.
struct Pixels {
    uint32_t width = 0, height = 0;
    int channels = 0;
    int bits = 8;
    std::vector<uint8_t> data;      // rows top to bottom, no padding
    std::vector<uint8_t> icc;       // colour profile of the picture, empty = sRGB
};
// PNG (every colour type and bit depth, palette, tRNS, Adam7 interlace, iCCP) and BMP (1/4/8-bit palette, 24 and
// 32 bit, BI_RGB and the usual BI_BITFIELDS). Own code, no library.
bool decode_png(const uint8_t* p, size_t n, Pixels& out, std::string& err);
bool decode_bmp(const uint8_t* p, size_t n, Pixels& out, std::string& err);
// zlib stream (RFC 1950/1951) to bytes; false if damaged or longer than `limit`
bool inflate_zlib(const uint8_t* p, size_t n, std::vector<uint8_t>& out, size_t limit);

enum Target : int { T_JXL_LOSSLESS = 0, T_JXL_LOSSY = 1 };
bool parse_target(const std::string& s, Target& t);

// Any picture (JPEG, PNG, BMP, JPEG XL) to a JPEG XL cover.
// - JPEG XL: stored as it is; with T_JXL_LOSSY a lossless one is coded again at `distance`.
// - JPEG: lossless recompression (the original JPEG can be restored bit for bit); T_JXL_LOSSY codes its pixels.
// - PNG, BMP: decoded and coded as lossless JPEG XL, or lossy at `distance` with T_JXL_LOSSY.
// Without libjxl in the program only JPEG XL input works.
bool to_jxl(const std::vector<uint8_t>& in, Target t, double distance, Cover& out, std::string& err);
bool have_jxl_encoder();

// Hooks set by cover_jxl.cpp
using ToJxl = bool (*)(const std::vector<uint8_t>& in, Source s, Target t, double distance, std::vector<uint8_t>& jxl, std::string& err);
ToJxl& to_jxl_hook();
// JPEG XL to 8-bit RGBA (straight alpha), colours as coded (no colour management)
using DecodeJxl = bool (*)(const uint8_t* p, size_t n, uint32_t& w, uint32_t& h, std::vector<uint8_t>& rgba, std::string& err);
DecodeJxl& decode_jxl_hook();

} // namespace lxvoxel::container::img
