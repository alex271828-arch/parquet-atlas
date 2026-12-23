// Continuous fold cover. Retain auxiliary folds through coalescing signs.
#include "hinge_arithmetic.hpp"
#include <cassert>
#include <climits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <iomanip>
#include <functional>
#include <cfenv>
#ifdef __FAST_MATH__
#error "Interval checks require IEEE rounding"
#endif
I operator-(I a) { return {-a.h, -a.l}; }
inline double mag(I x) { return max(abs(x.l), abs(x.h)); }
inline I cap(I a, I b) { return {max(a.l, b.l), min(a.h, b.h)}; }
double mid(I x) { return (x.l + x.h) * .5; }
struct Fold {
    I c, s;
};
struct Sector {
    I c, s;
    int n;
};
#include "hinge_geometry.hpp"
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
struct V {
    double x, y, z;
};
inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V operator*(double t, V a) { return {t * a.x, t * a.y, t * a.z}; }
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
            if (n == 4 && apart(h[i].c, cosine_bound(b, n, i)))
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
int seed_count = 2;
bool orbit_mode() { return seed_count != 2; }
bool replay_mode = false;
bool refined_mode = false;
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
    template <int n> void project(const Mask *D, Mask *S, uint64_t &visits) const {
        if (replay_mode) {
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
            visits += g.end - g.begin;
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
    LUT(string key) : t(key) {
        if (orbit_mode() && t.n == 5)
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
#include "hinge_linear.hpp"
struct Solver {
    int nv, ne, seed[3] = {}, test[2] = {};
    vector<int> orbit;
    int rep[MaxE] = {};
    Star v[MaxV];
    // Programs on a stream use the same mode and arithmetic. Each map
    // starts with a new Solver, while vertex types are built only once.
    set<string> kinds;
    int ends[MaxE][2], rank[MaxE] = {};
    uint64_t nodes = 0, visits = 0, leaves = 0, limit = 0, rows = 0;
    uint64_t branches = 0, children = 0, discrete_empty = 0, local_empty = 0;
    int depth = 0;
    bool read(istream &in) {
        if (!(in >> nv >> ne >> limit))
            return false;
        if (nv <= 0 || nv > MaxV || ne <= 0 || ne > MaxE)
            return false;
        for (int i = 0; i < seed_count; ++i)
            if (!(in >> seed[i]) || seed[i] < 0 || seed[i] >= ne)
                return false;
        if (orbit_mode()) {
            int size;
            if (!(in >> size) || size < 1 || size > ne)
                return false;
            orbit.resize(size);
            for (int &x : orbit)
                if (!(in >> x) || x < 0 || x >= ne)
                    return false;
        } else {
            for (int &x : test)
                if (!(in >> x) || x < 0 || x >= ne)
                    return false;
        }
        int incidence[MaxE] = {};
        for (int i = 0; i < ne; i++) {
            if (!(in >> ends[i][0] >> ends[i][1] >> rank[i]))
                return false;
            if (ends[i][0] < 0 || ends[i][0] >= ends[i][1] || ends[i][1] >= nv)
                return false;
        }
        for (int i = 0; i < nv; i++) {
            string s;
            in >> s;
            if (s.size() < (seed_count == 1 ? 3u : 4u) || s.size() > 5 ||
                s.find_first_not_of("345") != string::npos)
                return false;
            static map<string, unique_ptr<LUT>> tables;
            auto &p = tables[s];
            if (!p)
                p = make_unique<LUT>(s);
            if (kinds.insert(s).second)
                cout << "table " << s << " " << p->rows.size() << "\n";
            v[i].lut = p.get();
            for (int j = 0; j < (int)s.size(); j++) {
                int e;
                if (!(in >> e) || e < 0 || e >= ne || (ends[e][0] != i && ends[e][1] != i))
                    return false;
                if (find(v[i].e, v[i].e + j, e) != v[i].e + j)
                    return false;
                incidence[e]++;
                v[i].e[j] = e;
                v[i].to[j] = ends[e][0] + ends[e][1] - i;
            }
        }
        for (int i = 0; i < ne; i++)
            if (incidence[i] != 2)
                return false;
        if (orbit_mode())
            for (int i = 0; i < ne; ++i)
                if (!(in >> rep[i]) || rep[i] < 0 || rep[i] > i || rep[rep[i]] != rep[i])
                    return false;
        return true;
    }
    bool narrow(Box &b, Mask queue) {
        while (queue) {
            int i = low(queue);
            queue &= queue - 1;
            Star &u = v[i];
            auto &l = *u.lut;
            int n = l.t.n;
            int pivot = -1, best = INT_MAX;
            Mask D[5] = {}, S[5] = {};
            for (int j = 0; j < n; j++) {
                D[j] = b.w[u.e[j]];
                if (pop(D[j]) < best)
                    best = pop(D[j]), pivot = j;
            }
            ++visits;
            auto *entry = orbit_mode() && n == 5 ? &l.lookup(D) : nullptr;
            if (entry && equal(D, D + 5, entry->in)) {
                copy_n(entry->out, 5, S);
            } else {
                for (Mask g = D[pivot]; g; g &= g - 1) {
                    auto &Y = l.by[pivot][low(g)];
                    if (n == 5)
                        Y.project<5>(D, S, rows);
                    else if (n == 4)
                        Y.project<4>(D, S, rows);
                    else
                        Y.project<3>(D, S, rows);
                }
                if (entry) {
                    copy_n(D, 5, entry->in);
                    copy_n(S, 5, entry->out);
                }
            }
            if (!S[0])
                return false;
            for (int j = 0; j < n; j++)
                if (S[j] != D[j]) {
                    b.w[u.e[j]] = S[j];
                    queue |= bit(u.to[j]);
                }
        }
        return true;
    }
#include "hinge_methods.inc"
    bool dfs(Box &b, Mask todo, int dep) {
        depth = max(depth, dep);
        nodes++;
        if (dep > 240) {
            undecided++;
            return false;
        }
        if (limit && nodes + split > limit)
            return false;
        if (orbit_mode()) {
            // Choose a labelling with the largest absolute fold of this
            // edge orbit at seed[0]. Reflection makes it nonnegative.
            int last = high(b.w[seed[0]]);
            Mask allowed = (~Mask(0) >> (63 - last)) & (~Mask(0) << (63 - last));
            for (int e : orbit) {
                if (b.w[e] & ~allowed) {
                    b.w[e] &= allowed;
                    if (!b.w[e])
                        return true;
                    todo |= bit(ends[e][0]) | bit(ends[e][1]);
                }
            }
        }
        AngleBox x;
        for (int pass = 0; pass < 4; pass++) {
            if (!narrow(b, todo)) {
                discrete_empty++;
                return true;
            }
            todo = 0;
            int small = 0;
            for (int i = 0; i < ne; i++) {
                Mask m = b.w[i];
                x.a[i] = cap(b.a[i], {boundary(low(m), N), boundary(high(m) + 1, N)});
                if (x.a[i].l > x.a[i].h)
                    return true;
                small += high(m) - low(m) < 8;
            }
            if (orbit_mode() && !convex_orbits(x))
                return true;
            if (small < 4)
                break;
            if (seed_count == 2 && pass == 0) {
                Fold folds[MaxE];
                for (int i = 0; i < ne; i++)
                    folds[i] = range(x.a[i]);
                if (!pairs(folds))
                    return true;
            }
            if (!contract(x, false)) {
                local_empty++;
                return true;
            }
            for (int i = 0; i < ne; i++) {
                Mask m = b.w[i], d = m;
                while (d && boundary(low(d) + 1, N) < x.a[i].l)
                    d &= d - 1;
                while (d && boundary(high(d), N) > x.a[i].h)
                    d ^= bit(high(d));
                if (!d)
                    return true;
                if (d != m) {
                    b.w[i] = d;
                    todo |= bit(ends[i][0]) | bit(ends[i][1]);
                }
                b.a[i] = x.a[i];
            }
            if (!todo)
                break;
        }
        int pick = -1, score = INT_MAX;
        for (int i = 0; i < ne; i++) {
            Mask d = b.w[i];
            int width = high(d) - low(d) + 1;
            if (width <= 3)
                continue;
            int q = pop(d);
            int s = q * 4 + rank[i];
            if (width > 10)
                for (int j = 0; j < seed_count; ++j)
                    if (i == seed[j])
                        s = j;
            if (s < score)
                score = s, pick = i;
        }
        if (pick < 0)
            return continuous(b, dep);
        branches++;
        int step = high(b.w[pick]) - low(b.w[pick]) < 6 ? 2 : 4;
        for (Mask m = b.w[pick]; m;) {
            int j = low(m);
            Mask part = m & (j >= 64 - step ? ~Mask(0) : (bit(j + step) - 1));
            m ^= part;
            Box q = b;
            q.w[pick] = part;
            children++;
            if (!dfs(q, todo | bit(ends[pick][0]) | bit(ends[pick][1]), dep + 1))
                return false;
        }
        return true;
    }
    void run() {
        if (seed_count == 2)
            setup();
        cout << setprecision(17);
        Box b{};
        fill_n(b.a, ne, I(-Half, Half));
        fill_n(b.w, ne, ~Mask(0));
        if (orbit_mode())
            b.w[seed[0]] = ~Mask(0) << (N / 2);
        bool done = dfs(b, bit(nv) - 1, 0);
        cout << "summary covered=" << done << " nodes=" << nodes << " visits=" << visits
             << " terminals=" << leaves << " lifted=" << lifted << " contractions=" << local
             << " eliminations=" << global << " bisections=" << split << " joint_checks=" << paired
             << " joint_rejections=" << killed << " depth=" << depth << " unresolved=" << undecided
             << " branches=" << branches << " children=" << children
             << " table_rejections=" << discrete_empty << " local_rejections=" << local_empty
             << " refinements=" << refinements;
        if (orbit_mode())
            cout << " orbit_intersections=" << orbit_intersections;
        cout << endl;
    }
};
int main(int argc, char **argv) {
    bool stream = false;
    if (fegetround() != FE_TONEAREST)
        return 1;
    volatile double den = numeric_limits<double>::denorm_min();
    if (den + den == 0.)
        return 1;
    for (int i = 1; i < argc; ++i) {
        if (string(argv[i]) == "--one" && seed_count != 3)
            seed_count = 1;
        else if (string(argv[i]) == "--three" && seed_count != 1)
            seed_count = 3;
        else if (string(argv[i]) == "--stream")
            stream = true;
        else if (string(argv[i]) == "--replay")
            replay_mode = true;
        else if (string(argv[i]) == "--refined")
            refined_mode = true;
        else
            return 1;
    }
    do {
        Solver s;
        if (!s.read(cin))
            return 1;
        s.run();
    } while (stream && (cin >> ws).peek() != EOF);
}
