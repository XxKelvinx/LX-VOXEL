#pragma once
// Compiler differences in one place, so the same code builds with GCC, Clang and MSVC (v0.65.2).
#include <cmath>
#include <cstdint>
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#endif

// One inline namespace per instruction set around the headers with SIMD code (v0.65.2). The encoder and the decoder
// are compiled twice (SSE4.1 and AVX2, or once for NEON) from the same headers; without the tag the inline functions
// and member functions of both builds share one name, and the linker keeps one copy of each, so the AVX2 build could
// run the SSE4.1 copy against its own data layout (MSVC did, with heap corruption) or the SSE4.1 build an AVX2 copy.
// The inline namespace is transparent in the source: lx_tcq::x still names lx_tcq::isa_avx2::x.
#if defined(__AVX2__)
#define LX_ISA_BEGIN inline namespace isa_avx2 {
#elif defined(__ARM_NEON) || defined(__ARM_NEON__) || defined(__aarch64__) || defined(_M_ARM64)
#define LX_ISA_BEGIN inline namespace isa_neon {
#elif defined(__SSE4_1__)
#define LX_ISA_BEGIN inline namespace isa_sse41 {
#else
#define LX_ISA_BEGIN inline namespace isa_base {
#endif
#define LX_ISA_END }

// Force inlining of a function, or keep a function out of line.
#if defined(_MSC_VER) && !defined(__clang__)
#define LX_FORCEINLINE __forceinline
#define LX_NOINLINE_FN __declspec(noinline)
#else
#define LX_FORCEINLINE __attribute__((always_inline)) inline
#define LX_NOINLINE_FN __attribute__((noinline))
#endif

// Force inlining of a lambda: written after the parameter list. MSVC inlines small lambdas by itself.
#if defined(_MSC_VER) && !defined(__clang__)
#define LX_LAMBDA_INLINE
#else
#define LX_LAMBDA_INLINE __attribute__((always_inline))
#endif

// Number of leading zero bits of a nonzero 32-bit value.
static inline int lx_clz32(uint32_t v) {
#if defined(_MSC_VER) && !defined(__clang__)
    unsigned long i; _BitScanReverse(&i, v); return 31 - int(i);
#else
    return __builtin_clz(v);
#endif
}

// a*b+c with one rounding (the same result on every compiler, also without an FMA instruction).
static inline float lx_fmaf(float a, float b, float c) {
#if defined(_MSC_VER) && !defined(__clang__)
    return std::fmaf(a, b, c);
#else
    return __builtin_fmaf(a, b, c);
#endif
}
