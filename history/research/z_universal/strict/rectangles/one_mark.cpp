// Local obstruction for the seven one-mark collars left by the split-link test.
// c++ -std=c++20 -O3 one_mark.cpp -o one_mark && ./one_mark
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

// Closed dyadic intervals. The only floating-point operation is a seed
// for integer square root. Both inequalities on that root are checked.
using Int = int64_t;
using Wide = __int128;
constexpr int bits = 44;
constexpr Int S = Int(1) << bits;
struct I {
    Int l, u;
    I(int x = 0) : l(S * x), u(S * x) {}
    I(Int lo, Int hi) : l(lo), u(hi) {}
    bool ok() const { return l <= u; }
};
const I one(-S, S), unit(0, S);
I cap(I a, I b) {
    return {max(a.l, b.l), min(a.u, b.u)};
}
I operator-(I a) {
    return {-a.u, -a.l};
}
I operator+(I a, I b) {
    return {a.l + b.l, a.u + b.u};
}
I operator-(I a, I b) {
    return a + (-b);
}
I operator*(I a, I b) {
    Wide x = Wide(a.l) * b.l, y = Wide(a.l) * b.u, z = Wide(a.u) * b.l, w = Wide(a.u) * b.u;
    return {Int(min({x, y, z, w}) >> bits), Int((max({x, y, z, w}) + S - 1) >> bits)};
}
I sq(I x) {
    return cap(x * x, {0, 32 * S});
}
Int isqrt(Int a) {
    Wide h = Wide(max(Int(0), a)) * S;
    Int t = Int(sqrt(double(h)));
    while (Wide(t) * t > h)
        --t;
    while (Wide(t + 1) * (t + 1) <= h)
        ++t;
    return t;
}
I root(I x) {
    return {isqrt(x.l), isqrt(x.u) + 1};
}
// Only used for quantities known to have absolute value at most 1.
I div1(I a, I b) {
    if (b.l <= 0) return one;
    auto lower = [](Int n, Int d) -> Int {
        if (n <= -d) return -S;
        if (n > d) return S + 1;
        return Int((Wide(n) * S - (n < 0 ? d - 1 : 0)) / d);
    };
    return {lower(a.l, a.l < 0 ? b.l : b.u), -lower(-a.u, a.u > 0 ? b.l : b.u)};
}

// A fold is represented by simultaneous bounds on cosine and sine.
struct A {
    I c, s;
    A(I co = one, I si = unit) : c(co), s(si) {}
    bool tighten() {
        c = cap(c, one);
        s = cap(s, unit);
        if (!c.ok() || !s.ok()) return false;
        s = cap(s, root(1 - sq(c)));
        if (!s.ok()) return false;
        I h = root(1 - sq(s));
        c = cap(c, c.l >= 0 ? h : c.u <= 0 ? -h : I(-h.u, h.u));
        return c.ok();
    }
    bool meet(A t) {
        c = cap(c, t.c);
        s = cap(s, t.s);
        return tighten();
    }
};
A from(I x) {
    A t(x);
    t.tighten();
    return t;
}
A ang[10];
void setup() {
    ang[3] = from(I(S / 2, S / 2));
    ang[4] = from(0);
    ang[5] = from((1 - root(5)) * I(S / 4, S / 4));
    ang[6] = from(I(-S / 2, -S / 2));
}

// Sector i runs from ray i to ray i+1. a[i] is the exterior fold on ray i.
// rot(j,-1) reads backwards beginning with sector j, hence the index shift.
struct Star {
    string w;
    A a[5];
    int n() const { return int(w.size()); }
    char operator[](int i) const { return w[(i + n()) % n()]; }
    Star rot(int j, int dir = 1) const {
        Star y = *this;
        for (int i = 0; i < n(); i++) {
            int b = (j + dir * i + n()) % n();
            y.w[i] = w[b];
            y.a[i] = a[(b + (dir < 0)) % n()];
        }
        return y;
    }
    Star mir() const { return rot(0, -1); }
};
A sector(char ch) {
    return ang[ch - '0'];
}
I diagonal(A a, A b, A g) {
    return a.c * b.c - a.s * b.s * g.c;
}
A opp(A x, A y, I d) {
    return A(div1(x.c * y.c - d, x.s * y.s));
}
// The endpoint angle is the sum of angles on both sides of a diagonal.
// (p,sp) and (q,sq0) are their cosines and sines scaled by sin(diagonal).
// The fold is the supplement. Here d is the cosine of the diagonal.
A endangle(I p, I sp, A x, A y, A w, I d) {
    I z = 1 - sq(d);
    I q = div1(y.c - x.c * d, x.s);
    I sq0 = y.s * w.s;
    return {div1(sp * sq0 - p * q, z), div1(sp * q + p * sq0, z)};
}
I one_sine(A a, A b, A g, A h) {
    return (a.c * b.s + a.s * b.c * g.c) * h.s + a.s * g.s * h.c;
}
// For a four-ray link supply a[0], for five supply a[0] and a[1].
// All results are intersected with any previously assigned intervals.
// In the chain a,b,c the two interior folds are g,h. Close with e,f.
bool solve(Star &t) {
    const int n = t.n();
    A a = sector(t[-1]), b = sector(t[0]), c = sector(t[1]), e = sector(t[2]), f = sector(t[3]);
    auto &z = t.a;
    if (n == 3) {
        for (int i = 0; i < 3; i++)
            if (!z[i].meet(opp(sector(t[i - 1]), sector(t[i]), sector(t[i + 1]).c))) return false;
    } else if (n == 4) {
        A g = z[0];
        I D = diagonal(a, b, g);
        if (!z[2].meet(opp(c, e, D))) return false;
        D = cap(D, diagonal(c, e, z[2]));
        if (!D.ok()) return false;
        if (!z[1].meet(endangle(div1(a.c - b.c * D, b.s), a.s * g.s, c, e, z[2], D))) return false;
        if (!z[3].meet(endangle(div1(b.c - a.c * D, a.s), b.s * g.s, e, c, z[2], D))) return false;
    } else {
        A g = z[0], h = z[1];
        I d = diagonal(a, b, g) * c.c - (a.c * b.s + a.s * g.c * b.c) * c.s * h.c +
              a.s * c.s * g.s * h.s;
        if (!z[3].meet(opp(e, f, d))) return false;
        d = cap(d, diagonal(e, f, z[3]));
        if (!d.ok()) return false;
        I r = cap(unit, one_sine(a, b, g, h)), s = cap(unit, one_sine(c, b, h, g));
        if (!r.ok() || !s.ok()) return false;
        if (!z[2].meet(endangle(div1(diagonal(a, b, g) - c.c * d, c.s), r, e, f, z[3], d)))
            return false;
        if (!z[4].meet(endangle(div1(diagonal(b, c, h) - a.c * d, a.s), s, f, e, z[3], d)))
            return false;
    }
    return true;
}
int id;
bool works(char a, char b) {
    return !b || a == b || ((a == '3' || a == '6') && (b == '3' || b == '6'));
}
vector<Star> menu[2], rectangle_stars;
void init() {
    setup();
    set<string> ww;
    for (string w : {"33333", "53333", "5336", "5363", "5633", "566", "5353", "5533", "555", "556"})
        for (size_t i = 0; i < w.size(); i++)
            ww.insert(w.substr(i) + w.substr(0, i));
    for (auto w : ww)
        if (w[0] == '3' || w[0] == '6') menu[w[0] == '6'].push_back(Star{w, {}});
}
// c is the desired corner. g,h bound the folds before and after c.
// j,k are the sectors on the neighboring faces at the other ends of
// those two edges. k=0 leaves the second edge unconstrained.
template <class F> bool any_star(char c, char j, char k, A g, A h, bool allow, F test) {
    for (int l = 0; l <= int(allow); l++)
        for (auto &tmp : l ? rectangle_stars : menu[c == '6']) {
            if (tmp[0] != c || !works(tmp[-1], j) || !works(tmp[1], k)) continue;
            Star z = tmp;
            if (!z.a[0].meet(g) || !z.a[1].meet(h)) continue;
            if ((l || solve(z)) && test(z)) return true;
        }
    return false;
}

// The edge goes from x to y along the face under test, sector 0 at both.
// Return true for a possibility, including every unfinished exploration.
// New corners may be old vertices, including any of the rectangle corners
// unless this face already has its intersection with the rectangle.
bool follow(Star x, Star y, int dep, bool allow = true) {
    char a = x[0], b = y[0];
    if (!works(a, b)) return false;
    if (!dep || a == '4' || a == '5' || (a == '6' && b == '6')) return true;
    if (a == '6') return follow(y.mir(), x.mir(), dep, allow);
    char j = x[1], k = y[-1];
    A g = x.a[1], h = y.a[0];
    auto cross = [&](Star l, Star r) { return follow(l.rot(1), r.rot(-1), dep - 1); };
    // Triangle xyz. Each new edge may continue independently.
    if (b == '3' &&
        any_star('3', j, k, g, h, allow, [&](Star z) { return cross(x, z) && cross(z, y); }))
        return true;
    // Quadrangle xycd. With 33 use 3366. With 36 use 3636 or 3663.
    // Always solve a new obtuse corner first (at most four rays).
    auto quad = [&](Star d, Star c) { return cross(x, d) && cross(d, c) && cross(c, y); };
    if (any_star('6', j, 0, g, {}, allow, [&](Star d) {
            return any_star(b == '3' ? '6' : '3', d[1], k, d.a[1], h, allow,
                            [&](Star c) { return quad(d, c); });
        }))
        return true;
    if (b == '6' && any_star('6', k, 0, h, {}, allow, [&](Star c0) {
            auto c = c0.mir();
            return any_star('3', j, c[-1], g, c.a[0], allow, [&](Star d) { return quad(d, c); });
        }))
        return true;
    return false;
}

// tan(angle/2) on [0,1] covers [0,90 degrees].
A param(I t) {
    return A(div1(1 - sq(t), 1 + sq(t)), div1(2 * t, 1 + sq(t)));
}
bool possible(I x, I y, int depth) {
    // Rectangle MUU'M'. MM' is marked. M,U both start with the flank
    // sector on MU. D describes U' as viewed from the opposite flank.
    Star M, U, D;
    if (id == 41) {
        // At U read the folds m,r,rho,lambda,t in this order.
        Star B{"33433", {param(x), param(y)}};
        if (!solve(B)) return false;
        M = Star{"3364", {B.a[3]}};
        if (!solve(M)) return false;
        U = D = B.rot(3, -1);
    } else {
        M = id == 34 || id == 8 ? Star{"664", {}} : Star{"3364", {param(x)}};
        if (!solve(M)) return false;
        auto l = M.a[0];
        // For 34 the flank fold is fixed, leaving cos(t) free.
        if (id == 34)
            U = Star{"33334", {l, from(1 - 2 * x)}};
        else
            U = Star{id == 0 ? "3364" : id == 4 ? "3354" : id == 6 ? "3634" : "3534", {l}};
        if (!solve(U)) return false;
        U = U.mir();
        D = U;
        if (id == 25) {
            D = Star{"43333", {U.a[2], l}};
            if (!solve(D)) return false;
            D = D.rot(1, -1);
        }
    }
    rectangle_stars.clear();
    for (auto v : {M, U, D})
        for (int i = 0; i < v.n(); i++)
            for (int j : {-1, 1})
                rectangle_stars.push_back(v.rot(i, j));
    return follow(M, U, depth, false) && (id != 25 || follow(M, D, depth, false)) &&
           follow(U.rot(2), D.rot(2).mir(), depth, false);
}
int nodes, deepest;
void visit(I x, I y, int i) {
    nodes++;
    deepest = max(deepest, i);
    constexpr int depth = 6;
    if (!possible(x, y, depth)) return;
    if (i >= bits || id == 8) throw runtime_error("unresolved");
    if (id == 41 && i % 2) {
        Int mid = (y.l + y.u) / 2;
        visit(x, {y.l, mid}, i + 1);
        visit(x, {mid, y.u}, i + 1);
    } else {
        Int mid = (x.l + x.u) / 2;
        visit({x.l, mid}, y, i + 1);
        visit({mid, x.u}, y, i + 1);
    }
}

int main() {
    // Output: census row, total boxes visited, terminal boxes, max bisections.
    // Rows 15 and 31 are covered by the split-link lemma.
    init();
    // Positive control with two opposite marks. All four corners are 4336.
    // The common flank fold is X/2, with cos X = sqrt(5)/3.
    id = 0;
    I cosine = root((1 + div1(root(5), 3)) * I(S / 2, S / 2));
    I tangent = div1(root(1 - sq(cosine)), 1 + cosine);
    if (!possible(tangent, unit, 6)) throw runtime_error("positive control failed");
    for (int k : {4, 5, 6, 8, 25, 34, 41}) {
        id = k;
        nodes = deepest = 0;
        visit(unit, unit, 0);
        cout << id << ' ' << nodes << ' ' << (nodes + 1) / 2 << ' ' << deepest << endl;
    }
}
