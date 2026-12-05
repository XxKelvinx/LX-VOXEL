#pragma once
// Entropy of a uniformly quantised Laplacian (step delta, mean |x| = meanabs) and
// its tangent with respect to log2(delta).  With d = delta/meanabs, a = e^{-d/2},
// r = a^2, om = 1 - a, omr = 1 - r:
//   H = -om log2 om - a log2(omr/2) - a (1+r)/omr log2 a
//   dH/dlog2(delta) = -(d/2) a [ (ln om + 1) + (-ln(omr/2) + 2r/omr) + (-g' ln a - (1+r)/omr) ],
//   g' = (1+r)/omr + 4r/omr^2.
// Exact identities remove 4 of the 7 transcendental calls of the direct form:
//   ln a = -d/2,  ln omr = ln(1-a) + ln(1+a),  log2 x = ln x / ln 2.
// (5 -> 3 transcendental calls: exp in the caller, two log here.)
// Valid for 1e-15 <= a <= 1 - 1e-12 (callers keep their edge conventions).
#include <cmath>
#include <numbers>
namespace lx_rate {
struct LaplaceHS { double H, dHdx; };
inline LaplaceHS laplace_hs_interior(double d,double a){
    constexpr double LN2=std::numbers::ln2, INV_LN2=1.0/std::numbers::ln2;
    const double la=-0.5*d, l1=std::log(1.0-a), l2=std::log(1.0+a), lomr=l1+l2;   // log, not log1p: 11-14 vs 13-14 ns per pair here; a in [1e-15, 1-1e-12]
    const double r=a*a, om=1.0-a, omr=1.0-r, q=(1.0+r)/omr;
    const double H=-(om*l1+a*(lomr-LN2)+a*q*la)*INV_LN2;
    const double gp=q+4.0*r/(omr*omr);
    const double dHnat_da=(l1+1.0)+(-(lomr-LN2)+2.0*r/omr)+(-gp*la-q);
    return {H,-0.5*d*a*dHnat_da};
}
}
