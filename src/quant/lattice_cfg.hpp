#pragma once
#include <cmath>
#include <cstdint>
// Lattice family of the direct-coordinate tiles (VOX header flags bits 1..2).
//   0 = Barnes-Wall / Construction-D family: L_m = RM(1,m)+2RM(3,m)+4RM(5,m)+...+2^J Z^N
//       (m=6: BW64, m=4: BW16, m=3: E8, m=2: D4)
//   1 = checkerboard family D_N = RM(m-1,m) + 2Z^N
//   2 = scalar Z^N
//   4 = dependent scalar quantisation (4-state TCQ, VVC style): integer grid of
//       step Delta/2; Q0 = 2Z, Q1 = {2k - sgn k}; state' = T[state][k&1]
//   3 = AAC/MP3 power-law scalar quantiser: index q, reconstruction sign(q)|q|^{4/3}.
//       The decoder keeps integer arrays: reconstructions live on a 1/PL_S grid
//       (rec_int = round(PL_S |q|^{4/3}), dequantisation multiplies by 1/PL_S).
// The integer lattice is scaled so that both families have the covolume of
// D64 at the transmitted step: BW64 det 2^80, D64 det 2.
namespace lx_lattice {
enum Family : int { BW = 0, D = 1, Z = 2, PL = 3, TCQ = 4 };
inline double equal_volume_log2(int fam){ return fam==BW ? -79.0/64.0 : (fam==D ? -1.0/64.0 : (fam==TCQ ? -1.0 : 0.0)); }
inline float equal_volume_step(int fam){ return float(std::exp2(equal_volume_log2(fam))); }
constexpr int PL_S=64;
inline float rec_scale(int fam){ return fam==PL ? 1.0f/float(PL_S) : 1.0f; }
inline int32_t pl_rec(int32_t q){ const double a=std::pow(double(q<0?-q:q),4.0/3.0)*PL_S; const int32_t r=int32_t(std::llround(a)); return q<0?-r:r; }
inline int32_t pl_index(int32_t rec){ const double a=std::pow(double(rec<0?-rec:rec)/PL_S,0.75); const int32_t q=int32_t(std::llround(a)); return rec<0?-q:q; }
}
