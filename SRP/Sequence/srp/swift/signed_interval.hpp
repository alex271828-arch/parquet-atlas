#pragma once
// Trigonometric enclosures for signed half-fold angles.
#include "interval.hpp"
#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>

using namespace std;
using namespace srp_interval;

I operator-(I a) { return {-a.h, -a.l}; }
inline I cap(I a, I b) { return {max(a.l, b.l), min(a.h, b.h)}; }
double mid(I x) { return (x.l + x.h) * .5; }
struct Fold {
    I c, s;
};
struct Sector {
    I c, s;
    int n;
};

constexpr double Half = 0x1.921fb54442d19p+0;
const I unit(-1, 1);
struct Trig {
    double c, s;
};
// Taylor polynomials on [-1.571,1.571], truncation < 1e-20.
// Absolute term sum below 3, at most 64 roundings per path.
Trig cs(double x) {
    assert(abs(x) <= 1.571);
    double y = -x * x, c = 1, s = x, u = c, v = s;
    for (int j = 2; j <= 24; j += 2) {
        u *= y / (j * (j - 1));
        v *= y / (j * (j + 1));
        c += u;
        s += v;
    }
    return {c, s};
}
Fold range(I a) {
    auto [x, y] = cs(a.l);
    auto [u, v] = cs(a.h);
    I c(max(0., min(u, x) - 1e-13), a.l <= 0 && a.h >= 0 ? 1. : min(1., max(u, x) + 1e-13));
    I s = cap(unit, {y - 1e-13, v + 1e-13});
    return {cap(unit, cap(2 * sq(c) - 1, 1 - 2 * sq(s))), cap(unit, 2 * c * s)};
}
