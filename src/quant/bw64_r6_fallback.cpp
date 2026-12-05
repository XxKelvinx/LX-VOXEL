#include "bw64_r6_api.hpp"
#include <cmath>
#include <cstdint>
// Non-x86 builds: portable scalar BW64 search (same algorithm as the AVX2 kernel).
extern "C" float lx_bw64_r6_quant_scalar(const float*, const float*, float*);
namespace lx_bw64_r6 {
bool available() noexcept { return false; }
bool quantize(const float* x,const float* weights,std::int32_t* out,float* squared_error) noexcept {
    if(!x || !out) return false;
    for(int i=0;i<64;++i){ if(!std::isfinite(x[i]) || std::fabs(x[i])>1000000.0f) return false; if(weights && (!std::isfinite(weights[i]) || weights[i]<=0.f)) return false; }
    float tmp[64]; const float mse=lx_bw64_r6_quant_scalar(x,weights,tmp);
    for(int i=0;i<64;++i) out[i]=static_cast<std::int32_t>(std::nearbyint(tmp[i]));
    if(squared_error) *squared_error=mse;
    return true;
}
}
