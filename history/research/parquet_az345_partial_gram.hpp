// Necessary length-free conditions for a convex realization of an AZ345 patch.
// Include after the disk census Graph/Word definitions.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>

namespace az345_partial_gram {

// All operands are small integers in Z[sqrt(5)]. A simple path visits at most
// two opposite-ray pairs per vertex (at most 120 such pairs). Each additive
// step changes either coefficient by at most 10. Even the squared comparison
// of two squared intervals below fits int64; sign tests use a wider square.
struct Scalar {
    int64_t a, b;
    bool operator==(Scalar y) const { return a == y.a && b == y.b; }
    bool operator!=(Scalar y) const { return !(*this == y); }
    Scalar operator+(Scalar y) const { return {a + y.a, b + y.b}; }
    Scalar operator-(Scalar y) const { return {a - y.a, b - y.b}; }
    Scalar operator*(Scalar y) const { return {a * y.a + 5 * b * y.b, a * y.b + b * y.a}; }
    int sign() const {
        if (!a) return (b > 0) - (b < 0);
        if (!b || (a > 0) == (b > 0)) return a > 0 ? 1 : -1;
        return ((__int128(a) * a > 5 * __int128(b) * b) == (a > 0)) ? 1 : -1;
    }
};
constexpr Scalar zero{0, 0}, four{4, 0}, sixteen{16, 0};
// Four times the cosine of the corner angle for labels 3, 4, 5 and 6.
constexpr Scalar cos4[] = {{2, 0}, {0, 0}, {1, -1}, {-2, 0}};
struct Weight {
    Scalar product, radius2;
};
inline const Weight &weight(int a, int b) {
    static const auto table = [] {
        std::array<std::array<Weight, 4>, 4> pairs{};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                Scalar x = cos4[i], y = cos4[j];
                pairs[i][j] = {x * y, (sixteen - x * x) * (sixteen - y * y)};
            }
        return pairs;
    }();
    return table[a - 3][b - 3];
}

struct Star {
    int n = 0;
    std::array<int, 5> ray, sector;
    const Weight &at(int i) const { return weight(sector[(i + n - 1) % n], sector[i]); }
    int at_ray(int neighbor) const {
        for (int i = 0; i < n; ++i) if (ray[i] == neighbor) return i;
        throw std::logic_error("neighbor missing from a completed star");
    }
};
class Stars {
    const Graph &g;
    std::array<Star, 61> stars;
    uint64_t cached = 0;
public:
    explicit Stars(const Graph &graph) : g(graph) {}
    const Star &get(int v, int first = -1) {
        Star &out = stars[v];
        const uint64_t bit = uint64_t(1) << v;
        if (cached & bit) return out;
        cached |= bit;
        const int d = g.degree[v];
        if (d < 3 || d > 5) return out;
        if (first < 0) {
            for (int t = 0; t < 61; ++t) if (g.dir[v][t]) { first = t; break; }
            if (first < 0) return out;
        }
        int t = first;
        for (int i = 0; i < d; ++i) {
            const int dart = g.dir[v][t] - 1;
            if (dart < 0) return out;
            const Face &f = g.faces[dart / 8];
            const int k = dart % 8, m = int(f.v.size());
            out.ray[i] = t;
            out.sector[i] = words[f.word].a[k];
            t = f.v[(k + m - 1) % m];
            if (t == first) {
                if (i + 1 == d) out.n = d;
                break;
            }
        }
        return out;
    }
};

// Let y_e=16 sin(a)sin(b)cos(delta) for faces flanking e. Each AZ345
// face has the same sine at the two ends of any edge, so y_e agrees there.
// In the Gram matrix of three consecutive unit edge rays, the dot product
// of the two outer rays is cos(a)cos(b)+y_e/16 (orthogonal projection
// onto the plane normal to e). At a trivalent star this product is the
// cosine of the third sector. At a quadrivalent star the opposite ray
// describes the *same* two outer rays, transporting y by an additive offset.
// Strict convexity gives |y_e| < 16 sin(a)sin(b) on every proper edge.
struct Window {
    Scalar offset, radius2;
};
class Path {
    std::array<Window, 190> windows;
    int length = 0;
    bool fixed = false;
    Scalar anchor = zero;
public:
    bool anchor_at(Scalar value) {
        if (fixed) return value == anchor;
        fixed = true;
        anchor = value;
        return true;
    }
    void append(Scalar offset, const Weight &w) {
        if (length == int(windows.size())) throw std::logic_error("dihedral path exceeds edge bound");
        windows[length++] = {offset, w.radius2};
    }
    bool feasible() const {
        bool centered = true;
        for (int i = 0; i < length; ++i) {
            const Window &w = windows[i];
            if (fixed) {
                Scalar y = anchor + w.offset;
                if ((w.radius2 - y * y).sign() <= 0) return false;
            } else if (w.offset != zero) centered = false;
        }
        if (fixed || centered) return true;
        // All the open intervals for the unknown starting value must intersect.
        // Two with offset difference d are disjoint iff
        // d^2-r1^2-r2^2 >= 2*r1*r2. Compare exactly without square roots.
        for (int i = 0; i < length; ++i) for (int j = i + 1; j < length; ++j) {
            const Window &x = windows[i], &y = windows[j];
            Scalar d = x.offset - y.offset;
            Scalar t = d * d - x.radius2 - y.radius2;
            if (t.sign() >= 0 && (t * t - four * x.radius2 * y.radius2).sign() >= 0)
                return false;
        }
        return true;
    }
};

class Check {
    Stars stars;
    // The graph of weighted equalities has degree <=2. Its components are
    // paths or cycles; each original polyhedron edge occurs just once.
    std::array<uint64_t, 61> visited{};
    bool marked(int a, int b) const { return (visited[a] >> b) & 1; }
    void mark(int a, int b) {
        visited[a] |= uint64_t(1) << b;
        visited[b] |= uint64_t(1) << a;
    }
    bool trace(int previous, int at, Path &path, bool &cycle) {
        const int start = previous, end = at;
        Scalar offset = zero;
        for (;;) {
            const Star &s = stars.get(at, previous);
            if (s.n != 3 && s.n != 4) return true;
            int i = s.at_ray(previous);
            const Weight &in = s.at(i);
            if (s.n == 3) {
                Scalar opposite = cos4[s.sector[(i + 1) % 3] - 3];
                return path.anchor_at(four * opposite - in.product - offset);
            }
            const int j = (i + 2) % 4, next = s.ray[j];
            const Weight &out = s.at(j);
            offset = offset + in.product - out.product;
            if (marked(at, next)) {
                if (!((at == start && next == end) || (at == end && next == start)))
                    throw std::logic_error("opposite-ray path revisited a noninitial edge");
                cycle = true;
                return offset == zero;
            }
            mark(at, next);
            path.append(offset, out);
            previous = at;
            at = next;
        }
    }
public:
    explicit Check(const Graph &g) : stars(g) {}
    bool run(uint64_t changed) {
        changed &= (uint64_t(1) << 61) - 1;
        while (changed) {
            const int v = __builtin_ctzll(changed);
            changed &= changed - 1;
            const Star &s = stars.get(v);
            if (!s.n) continue;
            int perimeter = 0, longest = 0;
            for (int i = 0; i < s.n; ++i) {
                int degrees = angle(s.sector[i]);
                perimeter += degrees;
                longest = std::max(longest, degrees);
            }
            // A strictly convex spherical link has shorter perimeter than a
            // great circle and the longest side is shorter than the other arc.
            if (perimeter >= 360 || 2 * longest >= perimeter) return false;
            if (s.n == 5) continue;
            for (int i = 0; i < s.n; ++i) {
                const int u = s.ray[i];
                if (marked(v, u)) continue;
                mark(v, u);
                Path p;
                p.append(zero, s.at(i));
                bool cycle = false;
                if (!trace(v, u, p, cycle) || (!cycle && !trace(u, v, p, cycle)) || !p.feasible())
                    return false;
            }
        }
        return true;
    }
};

// Precondition for incremental use: the parent has passed this test, and
// changed contains every vertex incident to a newly placed face. Any new
// relation belongs to a component meeting changed. For a fresh replay,
// pass UINT64_MAX. Disconnected/open vertex fans contribute no fold equation.
inline bool possible(const Graph &g, uint64_t changed) { return Check(g).run(changed); }
} // namespace az345_partial_gram
