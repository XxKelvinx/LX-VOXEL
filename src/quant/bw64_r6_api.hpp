#pragma once
#include <cstdint>
namespace lx_bw64_r6 {
  // Compiled with AVX2+FMA, runtime hardware dispatch in separate baseline object.
  bool available() noexcept;
  // Returns false on unsupported architecture, bad input, or out-of-range coordinate.
  // On success the output is a valid integer point of Construction D
  // RM(1,6)+2 RM(3,6)+4 D64. Weighted requests use the identity-first permutation set; without AVX2+FMA the portable scalar search is used.
  bool quantize(const float x[64], const float* weights,
                std::int32_t out[64], float* squared_error=nullptr) noexcept;
}
