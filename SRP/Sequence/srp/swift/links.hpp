#pragma once
#include "signed_interval.hpp"

// Necessary conditions on a simple spherical vertex link.
// Sector i goes from ray i to ray i+1, with the fold at ray i taken first.
// Upper and lower bounds that touch a degeneracy are kept unless the
// forbidden contact is proved.

namespace hinge_detail {
inline int sign(I a) { return (a.l > 0.) - (a.h < 0.); }
inline I clip(I a) {
    if (a.l < -1.)
        a.l = -1.;
    if (a.h > 1.)
        a.h = 1.;
    return a; // l > h means there is no unit-circle fit
}
// For consecutive rays A,B,C,D, x at B and y at C, this is
// det(A,B,D) / sin(AB).  The reverse arguments give det(A,C,D)/sin(CD).
inline I side(Fold x, Fold y, Sector b, Sector c) {
    return x.s * (b.s * c.c + b.c * y.c * c.s) + x.c * y.s * c.s;
}
} // namespace hinge_detail

// AB and CD cross precisely in the strict alternating-sign case when no
// triple is coplanar.  A positive dependence of their two endpoint pairs
// gives a common point on both minor arcs, even before the star is closed.
inline bool crossing(Fold x, Fold y, Sector beta, Sector gamma, Sector delta) {
    const int s = hinge_detail::sign(x.s);
    if (!s || hinge_detail::sign(y.s) != s)
        return false;
    return hinge_detail::sign(hinge_detail::side(x, y, gamma, delta)) == -s &&
           hinge_detail::sign(hinge_detail::side(y, x, gamma, beta)) == -s;
}

// At a four-star the two complementary chains must give the same endpoint
// dot product.  At a five-star the remaining three sectors all have angles
// >= pi/3 and no one exceeds the sum of the other two.  Their perimeter
// bound alone gives no improvement over the full cosine interval.
inline I cosine_bound(const Sector *sectors, int i) {
    const I unit(-1., 1.);
    Sector a = sectors[(i + 3) % 4], b = sectors[i], c = sectors[(i + 1) % 4],
           d = sectors[(i + 2) % 4];
    if (!(a.s.l > 0. && b.s.l > 0.))
        return unit;
    return hinge_detail::clip((a.c * b.c - c.c * d.c + c.s * d.s * unit) / (a.s * b.s));
}

// For A,B,C,D,E in cyclic order only four folds are needed.  The unknown
// sign of det(A,B,D) determines whether AB meets CD or DE.  If it vanishes,
// D is a positive linear combination of A and B and lies inside the arc AB.
inline bool chain_crossing(Fold A, Fold B, Fold C, Fold E, Sector ab, Sector bc, Sector ea) {
    const int s = hinge_detail::sign(B.s);
    if (!s || hinge_detail::sign(C.s) != s || hinge_detail::sign(A.s) != -s ||
        hinge_detail::sign(E.s) != -s)
        return false;
    return hinge_detail::sign(hinge_detail::side(C, B, bc, ab)) == -s &&
           hinge_detail::sign(hinge_detail::side(E, A, ea, ab)) == s;
}

// Quaternion closure and the lookup table for each cyclic vertex type.
struct V {
    double x, y, z;
};
inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
struct Q {
    double w = 1, x = 0, y = 0, z = 0;
    Q fold(Trig a) const {
        return {w * a.c - x * a.s, x * a.c + w * a.s, y * a.c + z * a.s, z * a.c - y * a.s};
    }
    Q turn(Trig a) const {
        return {w * a.c - z * a.s, x * a.c + y * a.s, y * a.c - x * a.s, z * a.c + w * a.s};
    }
    V axis() const { return {1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)}; }
    V vec() const { return {x, y, z}; }
};
struct Type {
    int n;
    Sector b[5];
    Trig z[5];
    explicit Type(string key) : n(key.size()) {
        for (int j = 0; j < n; j++) {
            int k = key[j] - '0';
            assert(k >= 3 && k <= 5);
            z[j] = cs(Half * (k - 2) / k);
            I c(z[j].c - 1e-13, z[j].c + 1e-13), s(z[j].s - 1e-13, z[j].s + 1e-13);
            b[j] = {2 * sq(c) - 1, 2 * s * c, k};
        }
    }
    bool simple(const Fold *h) const {
        // A trivalent link has no nonadjacent arcs to test.
        if (n == 3)
            return true;
        for (int i = 0; i < n; i++) {
            int j = (i + 1) % n, k = (i + n - 1) % n;
            if (crossing(h[i], h[j], b[k], b[i], b[j]))
                return false;
            if (n == 5 &&
                chain_crossing(h[k], h[i], h[j], h[(i + 3) % n], b[k], b[i], b[(i + 3) % n]))
                return false;
            if (n == 4 && apart(h[i].c, cosine_bound(b, i)))
                return false;
            if (n == 4 && b[k].n + b[i].n == b[j].n + b[(i + 2) % n].n &&
                min(b[k].n, b[i].n) == min(b[j].n, b[(i + 2) % n].n)) {
                auto H = h[(i + 2) % 4];
                if (apart(h[i].s, H.s) || apart(h[i].c, H.c))
                    return false;
            }
        }
        return true;
    }
};
// For the centre product q, product exp(axis_i * delta_i) = -conj(q).
// Test projections of the linear image enlarged by R^2/2, where
// R=sum |delta_i|. All mixed partials have unit quaternion norm.
struct Linear {
    Q q;
    V a[5];
    void centre(const Type &t, const Trig *x) {
        q = Q();
        for (int j = 0; j < t.n; j++) {
            a[j] = q.axis();
            q = q.fold(x[j]).turn(t.z[j]);
        }
    }
    bool possible(int n, double w) {
        double r = n * w, err = .5 * r * r;
        if (1 + q.w > err + 1.e-10)
            return false;
        V v = q.vec();
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                V u = cross(a[i], a[j]);
                double s = 0;
                for (int k = 0; k < n; k++)
                    s += abs(dot(a[k], u));
                if (abs(dot(v, u)) > s * w + err * sqrt(dot(u, u)) + 1e-10)
                    return false;
            }
        return true;
    }
};
using Mask = uint64_t;
constexpr int N = 64, MaxE = 160, MaxV = 63;
inline Mask bit(int j) { return Mask(1) << j; }
int pop(Mask x) { return __builtin_popcountll(x); }
int low(Mask x) { return __builtin_ctzll(x); }
int high(Mask x) { return 63 - __builtin_clzll(x); }
using Row = array<unsigned char, 5>;
double boundary(int i, int n) { return Half * (2 * i - n) / n; }
struct Group {
    // For a given incoming bin, most consecutive groups from the dyadic
    // construction have a small image in every other coordinate.
    Mask m[5] = {};
    int begin, end;
};
struct Index {
    vector<Row> y;
    vector<Group> groups;
    void build(int n) {
        for (int i = 0; i < int(y.size()); i += 16) {
            int end = min(i + 16, int(y.size()));
            Group g{};
            g.begin = i;
            g.end = end;
            for (int k = i; k < end; k++)
                for (int j = 0; j < n; j++)
                    g.m[j] |= bit(y[k][j]);
            groups.push_back(g);
        }
    }
    template <int n> void project(const Mask *D, Mask *S, bool replay) const {
        if (replay) {
            for (const auto &r : y) {
                bool ok = true;
                for (int j = 0; j < n; j++)
                    if (!(D[j] & bit(r[j]))) {
                        ok = false;
                        break;
                    }
                if (ok)
                    for (int j = 0; j < n; j++)
                        S[j] |= bit(r[j]);
            }
            return;
        }
        for (const auto &g : groups) {
            const Mask *m = g.m;
            if (!(D[0] & m[0]) || !(D[1] & m[1]) || !(D[2] & m[2]) ||
                (n >= 4 && !(D[3] & m[3])) || (n == 5 && !(D[4] & m[4])))
                continue;
            Mask out = 0;
            for (int j = 0; j < n; j++)
                out |= m[j] & ~D[j];
            if (!out) {
                for (int j = 0; j < n; j++)
                    S[j] |= m[j];
                continue;
            }
            for (int k = g.begin; k < g.end; k++) {
                const auto &r = y[k];
                if (!(bit(r[0]) & D[0]) || !(bit(r[1]) & D[1]) || !(bit(r[2]) & D[2]) ||
                    (n >= 4 && !(bit(r[3]) & D[3])) || (n == 5 && !(bit(r[4]) & D[4])))
                    continue;
                for (int j = 0; j < n; j++)
                    S[j] |= bit(r[j]);
            }
        }
    }
};
struct LUT {
    Type t;
    // Direct-mapped cache of the exact support projection. Collisions
    // force a recomputation. Replay uses a different table walk.
    struct Entry {
        Mask in[5], out[5];
    };
    vector<Entry> cache;
    Entry &lookup(const Mask *d) {
        uint64_t h = d[0];
        for (int j = 1; j < 5; j++)
            h = (h ^ (h >> 32)) * 0x9e3779b97f4a7c15ull + d[j];
        return cache[(h * 0x9e3779b97f4a7c15ull) >> 48];
    }
    vector<Row> rows;
    Index by[5][N];
    Trig centres[N * 4];
    Fold bins[N * 4];
    bool good(Row r, int n) {
        Trig x[5];
        for (int j = 0; j < t.n; j++)
            x[j] = centres[n + r[j]];
        Linear L;
        L.centre(t, x);
        if (!L.possible(t.n, Half / n + 1e-14))
            return false;
        if (n >= 8) {
            Fold h[5];
            for (int j = 0; j < t.n; j++)
                h[j] = bins[n + r[j]];
            if (!t.simple(h))
                return false;
        }
        return true;
    }
    bool add(Row r, int n) {
        if (!good(r, n))
            return false;
        if (n == 2 * N)
            return true;
        for (int k = 0; k < (1 << t.n); k++) {
            Row u{};
            for (int j = 0; j < t.n; j++)
                u[j] = 2 * r[j] + ((k >> j) & 1);
            if (add(u, 2 * n) && n == N) {
                rows.push_back(r);
                return true;
            }
        }
        return false;
    }
    LUT(string key, bool cache_projections) : t(key) {
        if (cache_projections && t.n == 5)
            cache.resize(65536);
        for (int n = 1; n <= 2 * N; n *= 2)
            for (int i = 0; i < n; i++) {
                auto l = boundary(i, n), h = boundary(i + 1, n);
                centres[n + i] = cs((l + h) * .5);
                bins[n + i] = range({l, h});
            }
        add(Row{}, 1);
        for (Row r : rows)
            for (int j = 0; j < t.n; j++)
                by[j][r[j]].y.push_back(r);
        for (int j = 0; j < t.n; j++)
            for (auto &idx : by[j])
                idx.build(t.n);
    }
};
struct Star {
    LUT *lut;
    int e[5];
    int to[5];
};
struct Box {
    Mask w[MaxE];
    I a[MaxE];
};
