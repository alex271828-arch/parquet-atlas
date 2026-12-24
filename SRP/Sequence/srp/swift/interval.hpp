#pragma once
// Closed intervals for the signed fold and one-angle covers. All arithmetic
// requires round-to-nearest binary64 with gradual underflow.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#ifdef __FAST_MATH__
#error "Interval checks require IEEE rounding"
#endif

namespace srp_interval {
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(uint64_t) &&
              numeric_limits<double>::digits == 53 && numeric_limits<double>::max_exponent == 1024);

inline bool rounding_ok() {
    volatile double den = numeric_limits<double>::denorm_min();
    return fegetround() == FE_TONEAREST && den + den > 0.;
}

const double inf = numeric_limits<double>::infinity();
struct I {
    double l = 0, h = 0;
    I() = default;
    I(double n) : l(n), h(n) {}
    I(double a, double b) : l(a), h(b) {}
};
// Adjacent IEEE binary64 endpoints for finite doubles, including signed zero.
inline double step_out(double x, bool up) {
    if (x == 0.)
        return up ? numeric_limits<double>::denorm_min() : -numeric_limits<double>::denorm_min();
    uint64_t q;
    memcpy(&q, &x, sizeof(q));
    if ((x > 0) == up)
        ++q;
    else
        --q;
    memcpy(&x, &q, sizeof(q));
    return x;
}
inline bool zero(I v) { return v.l == 0. && v.h == 0.; }
inline I ext(double l, double h) {
    if (!isfinite(l) || !isfinite(h))
        return I(-inf, inf);
    return I(step_out(l, false), step_out(h, true));
}
inline I operator+(I a, I b) {
    if (zero(a))
        return b;
    if (zero(b))
        return a;
    return ext(a.l + b.l, a.h + b.h);
}
inline I operator-(I a, I b) {
    if (zero(a))
        return {-b.h, -b.l};
    if (zero(b))
        return a;
    return ext(a.l - b.h, a.h - b.l);
}
inline I operator*(I a, I b) {
    if (zero(a) || zero(b))
        return I(0);
    double v[] = {a.l * b.l, a.l * b.h, a.h * b.l, a.h * b.h};
    for (auto x : v)
        if (!isfinite(x))
            return I(-inf, inf);
    return ext(*min_element(v, v + 4), *max_element(v, v + 4));
}
inline I operator/(I a, I b) { return b.l > 0 ? a * ext(1 / b.h, 1 / b.l) : I(-inf, inf); }
inline I sq(I x) {
    if (zero(x))
        return I(0);
    return ext(x.l <= 0 && x.h >= 0 ? 0 : min(x.l * x.l, x.h * x.h), max(x.l * x.l, x.h * x.h));
}
inline bool apart(I x, I y) { return x.h < y.l || y.h < x.l; }
} // namespace srp_interval
