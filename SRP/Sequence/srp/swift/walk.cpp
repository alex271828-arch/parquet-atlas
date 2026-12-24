// One-angle subdivision. Arithmetic encloses the entire dyadic angle cell.
// A strict contradiction prunes a branch. Uncertain pivots, imprecise boxes
// and undecided terminal tests always request subdivision or leave the map open.
// Each worker has its own process and works on a single map at a time.
#include "interval.hpp"
#include <array>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
using namespace srp_interval;

// First-order Taylor enclosure c + x*e + r with e in [-1,1].
// Intersect with the independent natural interval at each operation.
double mag(I x) { return max(abs(x.l), abs(x.h)); }
I around(I x) {
    double m = mag(x);
    return {-m, m};
}
struct T {
    I c, x, r;
    double l, h;
    T() : T(0.) {}
    T(double v) : c(v), x(0), r(0), l(v), h(v) {}
    T(I a) : c(a), x(0), r(0), l(a.l), h(a.h) {}
    T(double a, double b) : T(I(a, b)) {}
    I box() const { return {l, h}; }
    I lin() const { return around(x); }
    I delta() const { return lin() + r; }
    static T form(I c, I x, I r, I natural) {
        T o;
        o.c = c;
        o.x = x;
        o.r = r;
        I full = c + o.delta();
        o.l = max(full.l, natural.l);
        o.h = min(full.h, natural.h);
        if (o.h < o.l)
            throw runtime_error("incompatible enclosures");
        if (mag(o.r) > 2 * mag(natural) + 1.e-15 || !isfinite(mag(o.r)))
            return T(natural);
        return o;
    }
};
T operator+(T a, T b) { return T::form(a.c + b.c, a.x + b.x, a.r + b.r, a.box() + b.box()); }
T operator-(T a, T b) { return T::form(a.c - b.c, a.x - b.x, a.r - b.r, a.box() - b.box()); }
T operator*(T a, T b) {
    I ra = a.c * b.r + b.c * a.r + a.delta() * b.delta();
    return T::form(a.c * b.c, a.c * b.x + b.c * a.x, ra, a.box() * b.box());
}
T sq(T a) {
    I rr = (I(2) * a.c) * a.r + sq(a.delta());
    return T::form(sq(a.c), I(2) * a.c * a.x, rr, sq(a.box()));
}
T operator/(T a, T b) {
    I natural = a.box() / b.box();
    if (!(b.c.l > 0 && b.l > 0))
        return T(natural);
    I c = a.c / b.c, x = (a.x - c * b.x) / b.c;
    I r = (a.r - c * b.r - (around(x)) * b.delta()) / b.box();
    return T::form(c, x, r, natural);
}
I rootI(I a) { return ext(sqrt(max(0., a.l)), sqrt(max(0., a.h))); }
T root(T a) {
    I natural = rootI(a.box());
    if (a.c.l <= 0)
        return T(natural);
    I c = rootI(a.c), x = a.x / (I(2) * c);
    I lin = around(x), denom = natural + c + lin;
    if (denom.l <= 0)
        return T(natural);
    return T::form(c, x, (a.r - sq(lin)) / denom, natural);
}
bool apart(T a, T b) { return apart(a.box(), b.box()); }

using P = array<T, 3>;
P operator+(P a, P b) {
    for (int i = 0; i < 3; i++)
        a[i] = a[i] + b[i];
    return a;
}
P operator-(P a, P b) {
    for (int i = 0; i < 3; i++)
        a[i] = a[i] - b[i];
    return a;
}
P operator*(P a, T b) {
    for (int i = 0; i < 3; i++)
        a[i] = a[i] * b;
    return a;
}
T norm(P a) { return sq(a[0]) + sq(a[1]) + sq(a[2]); }
T dot(P a, P b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P cross(P a, P b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

vector<T> R;
struct Op {
    int type, v, A, B, C;
    int d1, d2, d3, ab, ac, bc, other;
    int left = -1, right = -1;
    T x, y, dx, dy;
    vector<pair<int, int>> checks;
};
vector<Op> program;
vector<vector<pair<int, int>>> incident;
vector<P> points;
vector<bool> placed;
// A strict alternating circuit means the minor great arcs of two face sectors meet.
// The short arcs have angles strictly between 0 and pi at each regular corner.
vector<vector<array<int, 5>>> arcs;
int strict_sign(T a) { return (a.l > 0) - (a.h < 0); }
bool crossing(int i) {
    for (auto [v, a, b, c, d] : arcs[i]) {
        if (!placed[v] || !placed[a] || !placed[b] || !placed[c] || !placed[d])
            continue;
        P x = points[a] - points[v], y = points[b] - points[v], z = points[c] - points[v],
          w = points[d] - points[v];
        P n = cross(x, y);
        int abc = strict_sign(dot(n, z)), abd = strict_sign(dot(n, w));
        if (!abc || abd != -abc)
            continue;
        n = cross(z, w);
        int bcd = strict_sign(dot(n, y));
        if (bcd != abc)
            continue;
        if (strict_sign(dot(n, x)) == -abc)
            return true;
    }
    return false;
}

// Each triangle is contained in a convex regular face. A strictly interior
// intersection with the relative interior of a disjoint map edge is forbidden.
using Five = array<int, 5>;
using V3 = array<double, 3>;
vector<vector<Five>> piercings;
vector<V3> centers;

double orient_center(int a, int b, int c, int d) {
    auto &A = centers[a], &B = centers[b], &C = centers[c], &D = centers[d];
    double ux = B[0] - A[0], uy = B[1] - A[1], uz = B[2] - A[2];
    double vx = C[0] - A[0], vy = C[1] - A[1], vz = C[2] - A[2];
    double wx = D[0] - A[0], wy = D[1] - A[1], wz = D[2] - A[2];
    return (uy * vz - uz * vy) * wx + (uz * vx - ux * vz) * wy + (ux * vy - uy * vx) * wz;
}
int exact_orient(int a, int b, int c, int d) {
    return strict_sign(
        dot(cross(points[b] - points[a], points[c] - points[a]), points[d] - points[a]));
}
bool pierces_face(int i) {
    int label = program[i].v;
    for (int j = 0; j < 3; j++)
        centers[label][j] = (points[label][j].l + points[label][j].h) * 0.5;
    for (auto row : piercings[i]) {
        auto [a, b, c, p, q] = row;
        if (!placed[a] || !placed[b] || !placed[c] || !placed[p] || !placed[q])
            continue;
        // Floating tests can only skip a candidate. Every exclusion below uses five strict interval
        // signs.
        if (!(orient_center(a, b, c, p) * orient_center(a, b, c, q) < 0))
            continue;
        double ab = orient_center(p, q, a, b), bc = orient_center(p, q, b, c),
               ca = orient_center(p, q, c, a);
        if (!(ab * bc > 0 && ab * ca > 0))
            continue;
        int s = exact_orient(a, b, c, p);
        if (s == 0 || exact_orient(a, b, c, q) != -s)
            continue;
        s = exact_orient(p, q, a, b);
        if (s != 0 && exact_orient(p, q, b, c) == s && exact_orient(p, q, c, a) == s) {
            return true;
        }
    }
    return false;
}
// A visibility point belongs to all consistently oriented closed face halfspaces.
// Select candidate nonnegative multipliers by an ordinary floating LP, then
// verify the weighted necessary inequality using outward geometric enclosures.
struct FacePlane {
    array<int, 3> v;
    array<double, 4> plane;
};
vector<array<int, 3>> face_corners;
vector<pair<int, double>> dual_weights(const vector<FacePlane> &planes, int sign, double R) {
    const int m = int(planes.size()) + 3, n = 4;
    vector<array<double, 5>> tab(m + 1);
    vector<int> basic(m);
    array<int, 4> nonbasic{0, 1, 2, 3};
    double shift = 2;
    for (const auto &f : planes) {
        auto a = f.plane;
        double s = 0;
        for (int j = 0; j < 3; j++)
            s += abs(a[j]);
        shift = max(shift, abs(a[3]) + R * s + 2);
    }
    for (int i = 0; i < m; i++) {
        basic[i] = n + i;
        if (i < int(planes.size())) {
            auto a = planes[i].plane;
            for (int j = 0; j < 3; j++)
                tab[i][j] = sign * a[j];
            tab[i][3] = 1;
            tab[i][4] = shift + sign * (a[3] + R * (a[0] + a[1] + a[2]));
        } else {
            tab[i][i - int(planes.size())] = 1;
            tab[i][4] = 2 * R;
        }
    }
    tab[m][3] = -1;
    for (int iter = 0; iter < 120; iter++) {
        int s = 0;
        for (int j = 1; j < n; j++)
            if (tab[m][j] < tab[m][s])
                s = j;
        if (tab[m][s] >= -1e-10) {
            if (!(tab[m][4] < shift - 1e-9))
                return {};
            vector<pair<int, double>> weights;
            for (int j = 0; j < n; j++) {
                int k = nonbasic[j] - n;
                double w = tab[m][j];
                if (k >= 0 && k < int(planes.size()) && w > 0 && isfinite(w))
                    weights.emplace_back(k, w);
            }
            return weights;
        }
        int r = -1;
        double ratio = 1e300;
        for (int i = 0; i < m; i++)
            if (tab[i][s] > 1e-11) {
                double q = tab[i][4] / tab[i][s];
                if (q < ratio || (q == ratio && (r < 0 || basic[i] < basic[r]))) {
                    ratio = q;
                    r = i;
                }
            }
        if (r < 0)
            return {};
        double inv = 1 / tab[r][s];
        for (int i = 0; i <= m; i++)
            if (i != r)
                for (int j = 0; j <= n; j++)
                    if (j != s)
                        tab[i][j] -= tab[r][j] * tab[i][s] * inv;
        for (int j = 0; j <= n; j++)
            if (j != s)
                tab[r][j] *= inv;
        for (int i = 0; i <= m; i++)
            if (i != r)
                tab[i][s] *= -inv;
        tab[r][s] = inv;
        swap(basic[r], nonbasic[s]);
    }
    return {};
}
bool weight_contradiction(const vector<FacePlane> &f, const vector<pair<int, double>> &weights,
                          int sign) {
    P sum{T(0), T(0), T(0)};
    T offset(0);
    vector<P> normals;
    vector<T> offsets;
    for (auto [i, w] : weights) {
        auto [a, b, c] = f[i].v;
        P n = cross(points[b] - points[a], points[c] - points[a]) * T(sign);
        T d = dot(n, points[a]);
        sum = sum + n * T(w);
        offset = offset + d * T(w);
        normals.push_back(n);
        offsets.push_back(d);
    }
    // Four normals give exact cancelling cofactor weights. Certify their signs
    // for this entire box before using the resulting strictly negative offset.
    if (normals.size() == 4) {
        vector<T> co;
        int first = 0;
        bool uniform = true;
        for (int i = 0; i < 4; i++) {
            auto x = dot(normals[(i + 1) % 4], cross(normals[(i + 2) % 4], normals[(i + 3) % 4])) *
                     T(i % 2 ? -1. : 1.);
            int s = strict_sign(x);
            if (i == 0)
                first = s;
            if (!s || s != first) {
                uniform = false;
                break;
            }
            co.push_back(x);
        }
        if (uniform) {
            T total(0);
            for (int i = 0; i < 4; i++)
                total = total + co[i] * offsets[i];
            if ((total * T(first)).h < 0)
                return true;
        }
    }
    // Every unit edge connects two vertices; from the fixed corner at the origin
    // each lies at distance <= n-1. Any kernel point lies in their convex hull.
    I slack = offset.box();
    double radius = points.size();
    for (int j = 0; j < 3; j++)
        slack = slack + I(-radius, radius) * sum[j].box();
    return slack.h < 0;
}

bool visible() {
    vector<FacePlane> fs;
    double radius = points.size();
    for (auto v : face_corners) {
        auto [a, b, c] = v;
        if (!placed[a] || !placed[b] || !placed[c])
            continue;
        V3 A, B, C, u, w, n;
        double dd = 0;
        for (int j = 0; j < 3; j++) {
            A[j] = centers[a][j];
            B[j] = centers[b][j];
            C[j] = centers[c][j];
            u[j] = B[j] - A[j];
            w[j] = C[j] - A[j];
        }
        for (int j = 0; j < 3; j++) {
            int x = (j + 1) % 3, y = (j + 2) % 3;
            n[j] = u[x] * w[y] - u[y] * w[x];
            dd += A[j] * n[j];
        }
        if (isfinite(dd))
            fs.push_back({v, {n[0], n[1], n[2], dd}});
    }
    if (fs.size() < 4)
        return true;
    auto plus = dual_weights(fs, 1, radius);
    if (plus.empty())
        return true;
    auto minus = dual_weights(fs, -1, radius);
    if (minus.empty())
        return true;
    return !(weight_contradiction(fs, plus, 1) && weight_contradiction(fs, minus, -1));
}

// Local self-intersections. On a small sphere about a vertex each face
// contributes the minor arc between its two incident rays.
struct Link {
    int center;
    vector<int> rays;
    vector<array<int, 3>> folds;
};
vector<vector<Link>> completed;
uint64_t chain_rejections, fold_rejections, arc_rejections, pierce_rejections;
void prepare_links(const vector<vector<pair<int, int>>> &links, const vector<int> &at,
                   const set<pair<int, int>> &edges) {
    completed.assign(points.size(), {});
    for (int v = 0; v < int(points.size()); ++v) {
        if (links[v].size() < 4 || links[v].size() > 5)
            continue;
        Link link;
        link.center = v;
        int a = links[v][0].first, last = at[v];
        for (size_t j = 0; j < links[v].size(); ++j) {
            link.rays.push_back(a);
            last = max(last, at[a]);
            for (auto [b, c] : links[v])
                if (b == a) {
                    a = c;
                    break;
                }
        }
        const auto &r = link.rays;
        for (int i : r)
            for (int j : r)
                if (i < j && !edges.count(minmax(i, j))) {
                    for (auto [k, t] : links[i])
                        if (k != v && edges.count(minmax(j, k)) && at[k] <= last) {
                            link.folds.push_back({i, j, k});
                        }
                }
        if (r.size() == 5 || !link.folds.empty())
            completed[last].push_back(link);
    }
}

// A two-sector chain c,d,e can cross a,b even when the side of d is
// undecided. For each possible side of d one of c,d and d,e crosses.
// At zero the common ray d hits the interior of a,b.
template <class Orientation>
bool intersects(const vector<int> &r, Orientation sign, bool chains_only) {
    int n = r.size();
    for (int i = 0; i < n; i++) {
        int a = r[i], b = r[(i + 1) % n], c = r[(i + 2) % n], d = r[(i + 3) % n];
        int s = sign(a, b, c);
        if (!s)
            continue;
        int e = r[(i + 4) % n];
        if (chains_only && (n != 5 || sign(a, b, e) != -s))
            continue;
        if (sign(b, c, d) != s || sign(a, c, d) != -s)
            continue;
        if (!chains_only && sign(a, b, d) == -s)
            return true;
        if (n == 5 && sign(a, b, e) == -s && sign(b, d, e) == s && sign(a, d, e) == -s)
            return true;
    }
    return false;
}

// p,q are distinct rays ending at unit distance from both v and w.
// q-p is normal to w-v and to p+q-2v. Near a collision its magnitude
// disappears, but this normal can be well resolved. Keep both possible
// orientations of the normal unless each forces a local intersection.
bool folded_crossing(int i) {
    for (const auto &link : completed[i]) {
        int v = link.center;
        if (!placed[v] ||
            any_of(link.rays.begin(), link.rays.end(), [](int a) { return !placed[a]; }))
            continue;
        auto sign = [&](int a, int b, int c) { return exact_orient(v, a, b, c); };
        if (link.rays.size() == 5 && intersects(link.rays, sign, true)) {
            ++chain_rejections;
            return true;
        }
        for (auto fold : link.folds) {
            int p = fold[0], q = fold[1], w = fold[2];
            if (!placed[w])
                continue;
            bool near = true;
            for (int j = 0; j < 3; j++)
                if (max(points[p][j].h - points[q][j].l, points[q][j].h - points[p][j].l) > .15)
                    near = false;
            if (!near)
                continue;
            P u = points[p] - points[v], h = points[q] - points[v];
            P normal = cross(points[w] - points[v], u + h);
            auto test = [&](int orientation) {
                auto oriented = [&](int a, int b, int c) {
                    if ((a != p && b != p && c != p) || (a != q && b != q && c != q))
                        return sign(a, b, c);
                    // Cyclically move p to the first slot.
                    if (b == p) {
                        b = c;
                        c = a;
                    } else if (c == p) {
                        c = b;
                        b = a;
                    }
                    int factor = (b == q ? orientation : -orientation);
                    int other = (b == q ? c : b);
                    return factor * strict_sign(dot(cross(u, normal), points[other] - points[v]));
                };
                return intersects(link.rays, oriented, false);
            };
            if (test(1) && test(-1)) {
                ++fold_rejections;
                return true;
            }
        }
    }
    return false;
}

// The half-angle tangent traverses [0,1] on each quarter circle after
// choosing the cosine sign. Reflection in the base accounts for both hands.
T cs, sn;
T proper(double t, bool cosine) {
    T q(t), den = T(1) + sq(q);
    return cosine ? (T(1) - sq(q)) / den : T(2) * q / den;
}
void getangle(int k, int d, int sig) {
    double a = ldexp(k, -d), b = ldexp(k + 1, -d);
    I half(0.5);
    I c = (I(a) + I(b)) * half, r = (I(b) - I(a)) * half;
    T q = T::form(c, r, I(0), {a, b});
    T den = T(1) + sq(q);
    T cosine = (T(1) - sq(q)) / den, sine = T(2) * q / den;
    cosine.l = max(cosine.l, proper(b, true).l);
    cosine.h = min(cosine.h, proper(a, true).h);
    sine.l = max(sine.l, proper(a, false).l);
    sine.h = min(sine.h, proper(b, false).h);
    cs = cosine * T(sig ? -1 : 1);
    sn = sine * T(1);
}
void require(bool ok) {
    if (!ok)
        throw runtime_error("invalid or incomplete walk input");
}

T read_interval(istream &in) {
    double lo, hi;
    require(bool(in >> lo >> hi) && isfinite(lo) && isfinite(hi) && lo <= hi);
    return T(I(lo, hi));
}

// Return +1 if a terminal is certified, 0 if it needs refinement,
// -1 on cancellation. Branch signs are indexed by construction step.
using Terminal = int (*)(const double *, const int *, int, int, int);
Terminal terminal;
vector<int> signs;
vector<vector<array<int, 4>>> fan_checks;
// A four-cycle x,a,y,c of unit neighbors of a vertex b. Distinct a,b,c
// lie on the common unit-sphere circle of x,y. The two unit chords at b
// determine the third chord even in the limit of a folded realization.
bool compatible(int i) {
    for (auto [x, y, a, c] : fan_checks[i]) {
        if (!placed[x] || !placed[y] || !placed[a] || !placed[c])
            continue;
        T u = norm(points[x] - points[y]), v = norm(points[a] - points[c]);
        if (u.l > 3 || v.l > 3 || apart((T(4) - u) * (T(4) - v), T(4)))
            return false;
    }
    return true;
}
vector<double> box;
int depth, quadrant, cell_x;
uint64_t cells, nodes, leaves, pruned, unknown, local_nodes;
uint64_t node_limit;
struct NodeLimit {};
constexpr int max_depth = 29;

// Additional necessary metric tests for partial interval placements.
// Width thresholds only decide which tests to try. Every rejection below
// requires a strict interval inequality on an original geometric condition.
namespace strong {
struct Bisector {
    int p, q;
    vector<int> anchors;
};
vector<Bisector> bisectors;
vector<vector<int>> common;
vector<vector<array<int, 3>>> caps;
bool unit_edge(int a, int b) {
    for (auto [v, r] : incident[a])
        if (v == b && r == 1)
            return true;
    return false;
}

bool usable(int v) {
    if (!placed[v])
        return false;
    for (const auto &x : points[v])
        if (!(x.h - x.l < 0.2))
            return false;
    return true;
}

// Identical chord codes specify identical squared distances.
vector<int> equidistant(int p, int q) {
    vector<int> result;
    for (auto [v, c] : incident[p])
        for (auto [w, d] : incident[q])
            if (v == w && c == d)
                result.push_back(v);
    return result;
}
} // namespace strong

void prepare_strong(const vector<int> &at, const vector<vector<int>> &faces) {
    using namespace strong;
    const int n = int(at.size());
    // For any label U and square ABCD, d²(UA)+d²(UC)=d²(UB)+d²(UD).
    // Consequently three unit chords give the fourth. In particular U
    // may be the already placed, forbidden lift at a later sphere step.
    bool changed = true;
    while (changed) {
        changed = false;
        for (const auto &f : faces)
            if (f.size() == 4)
                for (int v = 0; v < n; v++) {
                    if (find(f.begin(), f.end(), v) != f.end())
                        continue;
                    int count = 0, w = -1;
                    for (int p : f) {
                        if (unit_edge(v, p))
                            ++count;
                        else
                            w = p;
                    }
                    if (count != 3)
                        continue;
                    incident[v].emplace_back(w, 1);
                    incident[w].emplace_back(v, 1);
                    if (at[v] > at[w])
                        program[at[v]].checks.emplace_back(w, 1);
                    else
                        program[at[w]].checks.emplace_back(v, 1);
                    changed = true;
                }
    }
    for (auto &o : program)
        if (o.type == 3) {
            if (!o.ab && unit_edge(o.A, o.B))
                o.ab = 1;
            if (!o.ac && unit_edge(o.A, o.C))
                o.ac = 1;
            if (!o.bc && unit_edge(o.B, o.C))
                o.bc = 1;
            if (o.other < 0 && o.d1 == 1 && o.d2 == 1 && o.d3 == 1)
                for (int w = 0; w < n; w++)
                    if (at[w] < at[o.v] && unit_edge(w, o.A) && unit_edge(w, o.B) &&
                        unit_edge(w, o.C)) {
                        o.other = w;
                        break;
                    }
        }
    common.assign(n, {});
    caps.assign(n, {});
    bisectors.clear();
    for (const auto &o : program)
        if (o.type == 3) {
            for (const auto &f : faces)
                if (f.size() == 4) {
                    for (int i = 0; i < 4; i++) {
                        int l = f[i], r = f[(i + 1) % 4], t = f[(i + 2) % 4], w = f[(i + 3) % 4];
                        auto tip = [](int v, int p, int q) {
                            return unit_edge(v, p) && unit_edge(v, q);
                        };
                        if (tip(o.A, t, w) && ((tip(o.B, l, w) && tip(o.C, r, t)) ||
                                               (tip(o.C, l, w) && tip(o.B, r, t))))
                            caps[o.v].push_back({l, r, w});
                    }
                }
            for (int w : equidistant(o.B, o.C))
                if (w != o.A && at[w] < at[o.v])
                    common[o.v].push_back(w);
        }
    for (int p = 0; p < n; ++p)
        for (int q = p + 1; q < n; ++q) {
            auto anchors = equidistant(p, q);
            if (anchors.size() >= 3)
                bisectors.push_back({p, q, anchors});
        }
}

// Called only for unit AB, AC and three unit distances to the new vertex.
// Put u=B-A, v=C-A, s=u+v, uv=u.v. The sphere foot is A+s/(2+2uv).
// Injectivity gives u!=v even if the interval for |u-v| contains zero.
// Both s and W-A are perpendicular to u-v. Projecting W-A orthogonally
// to s gives the altitude axis up to sign whenever that projection is
// nonzero. The caller takes both lifts and retains the original pivot
// if no such axis is certified.
bool strong_pivot(const Op &o, const P &s, const T &uv, P &delta) {
    for (int w : strong::common[o.v])
        if (strong::usable(w)) {
            P axis = cross(s, cross(s, points[w] - points[o.A]));
            T den = norm(axis);
            if (!(den.l > 0))
                continue;
            T height2 = (T(1) + T(2) * uv) / (T(2) * (T(1) + uv));
            delta = axis * root(height2 / den);
            return true;
        }
    return false;
}

bool strong_reject() {
    using namespace strong;
    // The midpoint and all equidistant anchors lie in the perpendicular
    // bisector plane of the two distinct labels p and q.
    for (const auto &pair : bisectors) {
        if (!usable(pair.p) || !usable(pair.q))
            continue;
        P sum = points[pair.p] + points[pair.q];
        int a = -1, b = -1;
        for (int w : pair.anchors)
            if (usable(w)) {
                if (a < 0)
                    a = w;
                else if (b < 0)
                    b = w;
                else if (strict_sign(dot(cross(points[b] - points[a], points[w] - points[a]),
                                         sum - points[a] * T(2))))
                    return true;
            }
    }
    // For a loose or missing X, its squared distances determine the dot
    // products U=(X-A).(B-A), V=(X-A).(C-A). Both Gram minors must be
    // nonnegative, even for collinear anchors. No division is needed.
    for (int v = 0; v < int(points.size()); ++v)
        if (!usable(v)) {
            const auto &row = incident[v];
            for (int i = 0; i < int(row.size()); ++i) {
                auto [a, ra] = row[i];
                if (!usable(a))
                    continue;
                T r = R[ra];
                for (int j = 0; j < i; ++j) {
                    auto [b, rb] = row[j];
                    if (!usable(b))
                        continue;
                    P u = points[b] - points[a];
                    T uu = norm(u), U = (uu + r - R[rb]) * T(0.5);
                    if ((r * uu - sq(U)).h < 0)
                        return true;
                    for (int k = 0; k < j; ++k) {
                        auto [c, rc] = row[k];
                        if (!usable(c))
                            continue;
                        P z = points[c] - points[a];
                        T zz = norm(z), V = (zz + r - R[rc]) * T(0.5);
                        T gram = r * norm(cross(u, z)) - sq(U) * zz - sq(V) * uu +
                                 T(2) * U * V * dot(u, z);
                        if (gram.h < 0)
                            return true;
                    }
                }
            }
        }
    return false;
}

void read_program(const char *data) {
    istringstream in(data);
    int n, r, dimension;
    require(bool(in >> n >> dimension >> r) && 4 <= n && n <= 4096 && dimension == 1 && 1 <= r &&
            r <= 256);
    R.assign(r + 1, T(0));
    for (int i = 1; i <= r; i++)
        R[i] = read_interval(in);
    program.assign(n, Op{});
    incident.assign(n, {});
    points.assign(n, P{});
    placed.assign(n, false);
    centers.resize(n);
    arcs.assign(n, {});
    piercings.assign(n, {});
    face_corners.clear();
    signs.assign(n, 0);
    box.resize(n * 6);
    vector<int> at(n, -1);
    int angles = 0;
    for (int i = 0; i < n; i++) {
        Op &o = program[i];
        require(bool(in >> o.type >> o.v >> o.A >> o.B >> o.C) && o.v >= 0 && o.v < n &&
                at[o.v] == -1);
        auto ready = [&](int w) { return w >= 0 && w < n && at[w] != -1; };
        auto code = [&](int k) { return k > 0 && k <= r; };
        if (o.type != 9)
            require(ready(o.A) && ready(o.B) && ready(o.C));
        if (o.type == 3) {
            require(bool(in >> o.d1 >> o.d2 >> o.d3 >> o.ab >> o.ac >> o.bc >> o.other));
            require(code(o.d1) && code(o.d2) && code(o.d3) && (o.ab == 0 || code(o.ab)) &&
                    (o.ac == 0 || code(o.ac)) && (o.bc == 0 || code(o.bc)) &&
                    (o.other == -1 || ready(o.other)));
        } else {
            o.x = read_interval(in);
            o.y = read_interval(in);
            if (o.type == 12) {
                ++angles;
                o.dx = read_interval(in);
                o.dy = read_interval(in);
            } else
                require(o.type == 2 || o.type == 9);
        }
        int count;
        require(bool(in >> count) && count >= 0 && count <= n);
        for (int j = 0; j < count; j++) {
            int w, t;
            require(bool(in >> w >> t) && ready(w) && code(t));
            o.checks.emplace_back(w, t);
            incident[o.v].emplace_back(w, t);
            incident[w].emplace_back(o.v, t);
        }
        at[o.v] = i;
    }
    require(angles == dimension);
    int nf;
    require(bool(in >> nf) && nf > 0 && nf <= 2 * n);
    vector<vector<int>> faces(nf);
    vector<vector<pair<int, int>>> links(n);
    set<pair<int, int>> edges;
    for (auto &f : faces) {
        int size;
        require(bool(in >> size) && size >= 3 && size <= n);
        f.resize(size);
        for (int &v : f)
            require(bool(in >> v) && v >= 0 && v < n);
        face_corners.push_back({f[0], f[1], f.back()});
        for (int i = 0; i < size; i++) {
            int a = f[(i + size - 1) % size], b = f[i], c = f[(i + 1) % size];
            links[b].emplace_back(a, c);
            edges.insert(minmax(a, b));
        }
    }
    string extra;
    require(!(in >> extra));
    for (int v = 0; v < n; v++) {
        for (auto [a, b] : links[v])
            for (auto [c, d] : links[v]) {
                if (a < c && a != d && b != c && b != d)
                    arcs[max({at[v], at[a], at[b], at[c], at[d]})].push_back({v, a, b, c, d});
            }
    }
    // Four consecutive distinct points with equal steps on the same
    // circle. The segment joining the two outer ones is parallel to the
    // middle edge. This gives a nonsingular normal when the outer tips
    // of a spherical construction are close together.
    for (auto &o : program)
        if (o.type == 3 && o.other < 0) {
            int a = o.A, b = o.B, c = o.C;
            auto edge = [&](int i, int j) { return edges.count(minmax(i, j)) > 0; };
            for (int v = 0; v < n; v++)
                if (v != a && edge(v, b) && edge(v, c)) {
                    for (auto [x, z] : links[a])
                        if (edge(v, x) && edge(b, x) && x != c)
                            for (auto [y, w] : links[a])
                                if (y != b && edge(v, y) && edge(x, y) && edge(y, c) &&
                                    at[x] < at[o.v] && at[y] < at[o.v]) {
                                    o.left = x;
                                    o.right = y;
                                }
                }
        }
    prepare_links(links, at, edges);
    prepare_strong(at, faces);
    fan_checks.assign(n, {});
    set<array<int, 4>> seen;
    for (int v = 0; v < n; v++) {
        for (auto [a, _] : links[v])
            for (auto [b, t] : links[v]) {
                if (a >= b)
                    continue;
                vector<int> opp;
                for (auto [c, w] : links[v])
                    if (edges.count(minmax(a, c)) && edges.count(minmax(b, c)))
                        opp.push_back(c);
                for (int x : opp)
                    for (int y : opp)
                        if (x < y && a < x && seen.insert({a, b, x, y}).second)
                            fan_checks[max({at[a], at[b], at[x], at[y]})].push_back({a, b, x, y});
            }
    }
    for (const auto &f : faces)
        for (auto [p, q] : edges) {
            if (find(f.begin(), f.end(), p) != f.end() || find(f.begin(), f.end(), q) != f.end())
                continue;
            for (size_t j = 2; j < f.size(); j++) {
                int a = f[0], b = f[j - 1], c = f[j];
                piercings[max({at[a], at[b], at[c], at[p], at[q]})].push_back({a, b, c, p, q});
            }
        }
}

struct Cancel {};
struct RoundingError {};
bool visit(int i);

// True means at least one branch still requires subdivision. An early
// return can only add work for the children, which rerun the whole walk.
bool next_point(int i, const P &p) {
    const Op &o = program[i];
    for (auto [w, r] : o.checks)
        if (placed[w] && apart(norm(p - points[w]), R[r]))
            return false;
    points[o.v] = p;
    placed[o.v] = true;
    bool live = false;
    if (compatible(i)) {
        if (crossing(i))
            ++arc_rejections;
        else if (pierces_face(i))
            ++pierce_rejections;
        else if ((depth < 5 || !folded_crossing(i)))
            live = visit(i + 1);
    }
    placed[o.v] = false;
    return live;
}

bool roots(int i, const P &m, const P &delta) {
    signs[i] = 1;
    if (next_point(i, m + delta))
        return true;
    signs[i] = -1;
    return next_point(i, m - delta);
}

bool terminal_box() {
    if (!visible())
        return false;
    for (size_t v = 0; v < points.size(); v++) {
        if (!placed[v])
            return true;
        for (int j = 0; j < 3; j++) {
            auto x = points[v][j];
            if (x.h - x.l > 0.045 || !isfinite(x.h - x.l))
                return true;
            box[6 * v + 2 * j] = x.l;
            box[6 * v + 2 * j + 1] = x.h;
        }
    }
    ++leaves;
    int status = terminal(box.data(), signs.data(), quadrant, depth, cell_x);
    if (!rounding_ok())
        throw RoundingError{};
    if (status < 0)
        throw Cancel{};
    return status == 0;
}

// Near a folded hinge, the default three anchors may coalesce. Keep the
// same angle box. Re-enclose the loose suffix using better conditioned
// triples of prescribed chords, independently of the missing points.
// Forgetting a weak enclosure here is safe: it enlarges the set tested.
bool refit(int count) {
    if (!count)
        return terminal_box();
    if (++local_nodes > 4096)
        return true;
    int label = -1;
    double best = 0;
    array<pair<int, int>, 3> triple;
    for (size_t i = 0; i < points.size(); ++i)
        if (!placed[i]) {
            const auto &row = incident[i];
            for (size_t j = 0; j < row.size(); j++)
                if (placed[row[j].first])
                    for (size_t k = 0; k < j; k++)
                        if (placed[row[k].first])
                            for (size_t l = 0; l < k; l++)
                                if (placed[row[l].first]) {
                                    auto a = centers[row[j].first], b = centers[row[k].first],
                                         c = centers[row[l].first];
                                    double area = 0;
                                    for (int r = 0; r < 3; r++) {
                                        int t = (r + 1) % 3;
                                        double z = (b[r] - a[r]) * (c[t] - a[t]) -
                                                   (b[t] - a[t]) * (c[r] - a[r]);
                                        area += z * z;
                                    }
                                    if (area > best) {
                                        label = i;
                                        best = area;
                                        triple = {row[j], row[k], row[l]};
                                    }
                                }
        }
    if (label < 0)
        return true;
    auto [x, y, z] = triple;
    P a = points[x.first], u = points[y.first] - a, v = points[z.first] - a;
    P w = cross(u, v);
    T uu = norm(u), vv = norm(v), uv = dot(u, v), D = norm(w);
    if (!(D.l > 0))
        return true;
    T r = R[x.second], p = (r - R[y.second] + uu) * T(.5), q = (r - R[z.second] + vv) * T(.5);
    T s = (p * vv - q * uv) / D, t = (q * uu - p * uv) / D, h = (r - s * p - t * q) / D;
    if (h.h < 0)
        return false;
    P m = a + u * s + v * t, d = w * root(h);
    auto test = [&](const P &point) {
        for (auto [i, code] : incident[label])
            if (placed[i] && apart(norm(point - points[i]), R[code]))
                return false;
        points[label] = point;
        for (int j = 0; j < 3; ++j)
            centers[label][j] = (point[j].l + point[j].h) * 0.5;
        placed[label] = true;
        bool possible = refit(count - 1);
        placed[label] = false;
        return possible;
    };
    return test(m + d) || test(m - d);
}

bool finish() {
    if (depth >= 8 && strong_reject())
        return false;
    if (depth < 11)
        return terminal_box();
    vector<int> loose;
    for (size_t v = 0; v < points.size(); v++) {
        bool bad = !placed[v];
        if (!bad)
            for (const auto &x : points[v])
                bad |= !(x.h - x.l <= 0.045);
        if (bad)
            loose.push_back(v);
    }
    if (loose.empty() || loose.size() > 8)
        return terminal_box();
    if (!visible())
        return false;
    auto original = points;
    auto known = placed;
    auto oldcenters = centers;
    for (int v : loose)
        placed[v] = false;
    bool live = refit(loose.size());
    points.swap(original);
    placed.swap(known);
    centers.swap(oldcenters);
    return live;
}

bool visit(int i) {
    if (nodes >= node_limit)
        throw NodeLimit{};
    ++nodes;
    if (i == (int)program.size())
        return finish();
    if (++local_nodes > 2048 && depth < max_depth)
        return true;
    const Op &o = program[i];
    signs[i] = 0;
    if (o.type == 9)
        return next_point(i, {o.x, o.y, T(0)});
    if (!placed[o.A] || !placed[o.B] || !placed[o.C])
        return visit(i + 1);
    P a = points[o.A], u = points[o.B] - a, v = points[o.C] - a;
    if (o.type == 2)
        return next_point(i, a + u * o.x + v * o.y);
    if (o.type == 12) {
        return next_point(i, a + u * o.x + (v + u * o.dx) * (o.y * cs) + cross(u, v) * (o.dy * sn));
    }
    T uu = o.ab ? R[o.ab] : norm(u), vv = o.ac ? R[o.ac] : norm(v);
    T uv = o.bc ? (uu + vv - R[o.bc]) * T(.5) : dot(u, v);
    if (o.ab == 1 && o.ac == 1 && o.d1 == 1 && o.d2 == 1 && o.d3 == 1) {
        // Three distinct unit-distance neighbors of a common point
        // cannot be collinear. In a realization uv is in [-1/2,1).
        if (uv.h < -.5 || uv.l > 1)
            return false;
        uv.l = max(-.5, uv.l);
        uv.h = min(1., uv.h);
        T plus = T(1) + uv, minus = T(1) - uv;
        P m = a + (u + v) * (T(.5) / plus);
        if (o.other >= 0 && placed[o.other])
            return next_point(i, m * T(2) - points[o.other]);
        if (o.left >= 0 && placed[o.left] && placed[o.right]) {
            P normal = cross(u + v, points[o.left] - points[o.right]);
            T r = (T(1) + T(2) * uv) / (T(4) * sq(plus));
            return roots(i, m, normal * root(r));
        }
        if (uv.h > 0.97) {
            P delta;
            if (strong_pivot(o, u + v, uv, delta))
                return roots(i, m, delta);
            // Three adjacent edges of a unit square have equilateral
            // tips B,A,C, with A unit from B and C. In square coordinates
            // A=(1/2,b,c), B=(x,1/2,z), C=(1-y,1/2,w). Both (x,z) and
            // (y,w) solve x²+z²=3/4, x+2cz=b. If equal, B-C is parallel
            // to the bottom edge. Otherwise B-C=(-H,0,±2√H)/(1+4c²)
            // with H=3(1+4c²)/4-b²=2b(3-2b). Injectivity allows division
            // by √H on this second branch. Keep all three possible axes.
            for (auto [l, r, e] : strong::caps[o.v]) {
                if (!placed[l] || !placed[r] || !placed[e])
                    continue;
                P X = points[r] - points[l], Y = points[e] - points[l], Z = cross(X, Y);
                T b = norm(points[o.A] - points[l]) * T(.5);
                T H = T(2) * b * (T(3) - T(2) * b);
                if (H.h < 0)
                    return false;
                array<P, 3> axes = {X, X * root(H) + Z * T(2), X * root(H) - Z * T(2)};
                T height2 = (T(1) + T(2) * uv) / (T(2) * (T(1) + uv));
                bool valid = true;
                for (P &axis : axes) {
                    axis = cross(u + v, axis);
                    T den = norm(axis);
                    if (!(den.l > 0)) {
                        valid = false;
                        break;
                    }
                    axis = axis * root(height2 / den);
                }
                if (valid) {
                    for (const P &step : axes)
                        if (roots(i, m, step))
                            return true;
                    return false;
                }
            }
        }
        if (!(minus.l > 0))
            return visit(i + 1);
        T h = (T(1) + T(2) * uv) / (T(2) * minus * sq(plus));
        if (h.h < 0)
            return false;
        return roots(i, m, cross(u, v) * root(h));
    }
    P w = cross(u, v);
    T D = uu * vv - sq(uv), dd = norm(w);
    D.l = max(D.l, dd.l);
    D.h = min(D.h, dd.h);
    if (D.h < D.l || D.h < 0)
        return false;
    if (!(D.l > 0))
        return visit(i + 1);
    if (o.other >= 0 && placed[o.other]) {
        P b = points[o.other];
        return next_point(i, b + w * (T(2) * dot(w, a - b) / D));
    }
    T p = (R[o.d1] - R[o.d2] + uu) * T(.5), q = (R[o.d1] - R[o.d3] + vv) * T(.5);
    T s = (p * vv - q * uv) / D, t = (q * uu - p * uv) / D, h = (R[o.d1] - s * p - t * q) / D;
    if (h.h < 0)
        return false;
    return roots(i, a + u * s + v * t, w * root(h));
}

// True means that every branch over this closed interval has been resolved.
// After subdivision each child repeats the walk from the fixed face.
bool scan(int q, int d, int x) {
    ++cells;
    depth = d;
    quadrant = q;
    cell_x = x;
    getangle(x, d, q);
    local_nodes = 0;
    if (!visit(0)) {
        ++pruned;
        return true;
    }
    if (d == max_depth) {
        ++unknown;
        return false;
    }
    return scan(q, d + 1, 2 * x) && scan(q, d + 1, 2 * x + 1);
}
} // namespace

extern "C" int srp_angle_search(const char *data, Terminal fn, uint64_t *counts, uint64_t limit) {
    if (!rounding_ok())
        return 6;
    node_limit = limit;
    chain_rejections = fold_rejections = arc_rejections = pierce_rejections = 0;
    terminal = fn;
    cells = nodes = leaves = pruned = unknown = 0;
    int code = 0;
    try {
        read_program(data);
        if (!scan(0, 0, 0) || !scan(1, 0, 0))
            code = 1;
    } catch (const RoundingError &) {
        code = 6;
    } catch (const NodeLimit &) {
        code = 5;
    } catch (const Cancel &) {
        code = 3;
    } catch (const std::exception &) {
        code = 4;
    }
    counts[0] = cells;
    counts[1] = nodes;
    counts[2] = leaves;
    counts[3] = pruned;
    counts[4] = unknown;
    counts[5] = arc_rejections;
    counts[6] = pierce_rejections;
    counts[7] = chain_rejections;
    counts[8] = fold_rejections;
    return code;
}
