#include <sstream>
#include <set>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
const double inf = numeric_limits<double>::infinity();
struct I {
    double l = 0, h = 0;
    I() = default;
    I(double n) : l(n), h(n) {}
    I(double a, double b) : l(a), h(b) {}
};
// Adjacent IEEE binary64 endpoints for finite doubles, including signed zero.
static_assert(numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(uint64_t));
double step_out(double x, bool up) {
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
bool zero(I v) { return v.l == 0. && v.h == 0.; }
I ext(double l, double h) {
    if (!isfinite(l) || !isfinite(h))
        return I(-inf, inf);
    return I(step_out(l, false), step_out(h, true));
}
I operator+(I a, I b) {
    if (zero(a))
        return b;
    if (zero(b))
        return a;
    return ext(a.l + b.l, a.h + b.h);
}
I operator-(I a, I b) {
    if (zero(a))
        return {-b.h, -b.l};
    if (zero(b))
        return a;
    return ext(a.l - b.h, a.h - b.l);
}
I operator*(I a, I b) {
    if (zero(a) || zero(b))
        return I(0);
    double v[] = {a.l * b.l, a.l * b.h, a.h * b.l, a.h * b.h};
    for (auto x : v)
        if (!isfinite(x))
            return I(-inf, inf);
    return ext(*min_element(v, v + 4), *max_element(v, v + 4));
}
I operator/(I a, I b) { return b.l > 0 ? a * ext(1 / b.h, 1 / b.l) : I(-inf, inf); }
I sq(I x) {
    if (zero(x))
        return I(0);
    return ext(x.l <= 0 && x.h >= 0 ? 0 : min(x.l * x.l, x.h * x.h), max(x.l * x.l, x.h * x.h));
}
bool apart(I x, I y) { return x.h < y.l || y.h < x.l; }
