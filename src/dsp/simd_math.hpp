#pragma once
// Vectorised elementary functions for encoder-side analysis (never in the
// decoder's normative path).  log uses the classic Cephes logf decomposition:
//   u = 2^e * m,  m in [sqrt(1/2), sqrt(2)),  log u = e ln2 + log m,
// log m = t - t^2/2 + t^3 P(t)  (t = m - 1, degree-8 minimax P), ln2 split into
// a short high part and a correction so e ln2 is exact to float precision.
// log1p adds Goldberg's compensation  (x - (u - 1)) / u  for u = 1 + x, which
// keeps full relative accuracy for small x.  Max error ~1-2 ulp for x >= 0.
#if defined(__AVX2__)
#include <immintrin.h>
namespace lx_simd {
static inline __m256 log8(__m256 u){
    const __m256 one=_mm256_set1_ps(1.0f), half=_mm256_set1_ps(0.5f);
    __m256i ui=_mm256_castps_si256(u);
    __m256i e=_mm256_sub_epi32(_mm256_srli_epi32(ui,23),_mm256_set1_epi32(126));
    __m256 m=_mm256_castsi256_ps(_mm256_or_si256(_mm256_and_si256(ui,_mm256_set1_epi32(0x007fffff)),_mm256_set1_epi32(0x3f000000)));   // [0.5,1)
    const __m256 lt=_mm256_cmp_ps(m,_mm256_set1_ps(0.707106781186547524f),_CMP_LT_OQ);                                                   // m < sqrt(1/2): use 2m, e-1
    e=_mm256_sub_epi32(e,_mm256_and_si256(_mm256_castps_si256(lt),_mm256_set1_epi32(1)));
    const __m256 t=_mm256_sub_ps(_mm256_add_ps(m,_mm256_and_ps(lt,m)),one);
    const __m256 ef=_mm256_cvtepi32_ps(e);
    const __m256 z=_mm256_mul_ps(t,t);
    __m256 y=_mm256_set1_ps(7.0376836292e-2f);
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(-1.1514610310e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(1.1676998740e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(-1.2420140846e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(1.4249322787e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(-1.6668057665e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(2.0000714765e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(-2.4999993993e-1f));
    y=_mm256_fmadd_ps(y,t,_mm256_set1_ps(3.3333331174e-1f));
    y=_mm256_mul_ps(_mm256_mul_ps(y,t),z);
    y=_mm256_fmadd_ps(ef,_mm256_set1_ps(-2.12194440e-4f),y);       // ln2 = 0.693359375 - 2.12194440e-4
    y=_mm256_fnmadd_ps(half,z,y);
    return _mm256_fmadd_ps(ef,_mm256_set1_ps(0.693359375f),_mm256_add_ps(t,y));
}
// x >= 0 (finite).
static inline __m256 log1p8(__m256 x){
    const __m256 one=_mm256_set1_ps(1.0f);
    const __m256 u=_mm256_add_ps(one,x);
    const __m256 c=_mm256_div_ps(_mm256_sub_ps(x,_mm256_sub_ps(u,one)),u);
    return _mm256_add_ps(log8(u),c);
}
}
#endif
