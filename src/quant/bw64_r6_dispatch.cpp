#include "bw64_r6_api.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <cstdint>
#if defined(_MSC_VER)
# include <intrin.h>
#endif

extern "C" float lx_bw64_r6_quant_avx2(const float*, const float*, float*);
extern "C" float lx_bw64_r6_quant_scalar(const float*, const float*, float*);
namespace lx_bw64_r6 {
static bool has_avx2_fma() noexcept {
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#elif defined(_M_X64) && defined(_MSC_VER)
    int regs[4]{};
    __cpuid(regs,1);
    const bool osxsave = (regs[2] & (1<<27))!=0;
    const bool avx = (regs[2] & (1<<28))!=0;
    const bool fma = (regs[2] & (1<<12))!=0;
    if(!osxsave || !avx || !fma) return false;
    const unsigned long long xcr0 = _xgetbv(0);
    if((xcr0 & 6)!=6) return false;
    __cpuidex(regs,7,0);
    return (regs[1] & (1<<5))!=0;
#else
    return false;
#endif
}
bool available() noexcept { static const bool supported=has_avx2_fma(); return supported; }
bool quantize(const float x[64],const float* weights,std::int32_t out[64],float* squared_error) noexcept {
    if(!x || !out) return false;
    // Kernel uses int32 parity arithmetic; reject nonfinite / excessive inputs.
    for(int i=0;i<64;++i){
        if(!std::isfinite(x[i]) || std::fabs(x[i])>1000000.0f) return false;
        if(weights && (!std::isfinite(weights[i]) || weights[i]<=0.f)) return false;
    }
    alignas(32) std::array<float,64> tmp{};
    const float mse=available()?lx_bw64_r6_quant_avx2(x,weights,tmp.data()):lx_bw64_r6_quant_scalar(x,weights,tmp.data());
    if(!std::isfinite(mse)) return false;
    for(int i=0;i<64;++i){
        if(!std::isfinite(tmp[i]) || std::fabs(tmp[i])>1000008.0f) return false;
    }
    for(int i=0;i<64;++i) out[i]=static_cast<std::int32_t>(std::nearbyint(tmp[i]));
    if(squared_error) *squared_error=mse;
    return true;
}
}
