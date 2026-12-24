// Signed fold cover. Keep auxiliary folds independent through coalescing
// signs. A fresh Solver owns each map. Only vertex tables and their exact
// support projections are shared within a stream.
#include "linear.hpp"
#include <map>
#include <memory>
#include <set>
#include <climits>
#include <iomanip>

using Tables = map<string, unique_ptr<LUT>>;

struct Solver {
    const int seed_count;
    const bool replay;
    Tables &tables;

    Solver(int k, bool reference, Tables &cache)
        : seed_count(k), replay(reference), tables(cache) {}

    // For one or three seeds, restrict the first seed by reflection and
    // the stabilizer orbit. Two seeds use joint closure contractions.
    bool orbit_mode() const { return seed_count != 2; }

    int nv, ne, seed[3] = {}, test[2] = {};
    vector<int> orbit;
    int rep[MaxE] = {};
    Star v[MaxV];
    set<string> kinds;
    int ends[MaxE][2], rank[MaxE] = {};
    uint64_t nodes = 0, visits = 0, leaves = 0, limit = 0;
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
            auto &p = tables[s];
            if (!p)
                p = make_unique<LUT>(s, orbit_mode());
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
                        Y.project<5>(D, S, replay);
                    else if (n == 4)
                        Y.project<4>(D, S, replay);
                    else
                        Y.project<3>(D, S, replay);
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

    Plane plane[2][2];
    // In a one-sign box any embedded solution is weakly convex. Its
    // intrinsic metric determines it up to isometry, so every labelled
    // face-map automorphism preserves the folds. Intersect closed intervals
    // (two adjacent bins can share an endpoint). This never asserts a root.
    uint64_t orbit_intersections = 0;
    bool convex_orbits(AngleBox &box) {
        bool pos = true, neg = true;
        for (int i = 0; i < ne; ++i) {
            pos &= box.a[i].l >= 0;
            neg &= box.a[i].h <= 0;
            if (!pos && !neg)
                return true;
        }
        ++orbit_intersections;
        for (int i = 0; i < ne; ++i) {
            I &t = box.a[rep[i]];
            t = cap(t, box.a[i]);
            if (t.l > t.h)
                return false;
        }
        for (int i = 0; i < ne; ++i)
            box.a[i] = box.a[rep[i]];
        return true;
    }
    uint64_t lifted = 0, local = 0, global = 0, undecided = 0, paired = 0, killed = 0, split = 0,
             refinements = 0;
    void setup() {
        for (int j = 0; j < 2; j++)
            for (int s = 0; s < 2; s++) {
                Plane &d = plane[j][s];
                d.vertex = ends[test[j]][s];
                d.known = 0;
                d.slot = -1;
                Star &u = v[d.vertex];
                int n = u.lut->t.n;
                for (int i = 0; i < n; i++) {
                    if (u.e[i] == test[j])
                        d.slot = i;
                    if (rank[u.e[i]] < rank[test[j]])
                        d.known |= 1 << i;
                }
                assert(d.slot >= 0 && pop(d.known) == n - 3);
            }
    }
    bool pairs(const Fold *f) {
        paired++;
        for (int j = 0; j < 2; j++) {
            Line L[2];
            for (int k = 0; k < 2; k++) {
                auto d = plane[j][k];
                Star &u = v[d.vertex];
                L[k] = equation(u.lut->t, u.e, f, d.slot, d.known);
            }
            if (!possible_pair(L[0], L[1], f[test[j]])) {
                killed++;
                return false;
            }
        }
        return true;
    }
    bool contract(AngleBox &b, bool use_global) {
        local++;
        double w[MaxE], a[MaxE];
        Trig x[MaxE];
        for (int i = 0; i < ne; i++) {
            I y = b.a[i];
            a[i] = mid(y);
            w[i] = max(a[i] - y.l, y.h - a[i]) + 1e-15;
            x[i] = cs(a[i]);
        }
        RowEq eq[MaxV * 3];
        for (int i = 0; i < nv; i++) {
            auto &u = v[i];
            Type &t = u.lut->t;
            int n = t.n;
            Trig z[5];
            double R = 0;
            for (int j = 0; j < n; j++)
                z[j] = x[u.e[j]], R += w[u.e[j]];
            if (!use_global && R > 1.2)
                continue;
            Linear L;
            L.centre(t, z);
            auto y = L.q.vec();
            V *g = L.a;
            if (1 + L.q.w > .5 * R * R + 1e-11)
                return false;
            if (use_global) {
                RowEq *block = eq + 3 * i;
                for (int k = 0; k < 3; k++) {
                    auto &q = block[k];
                    fill_n(q.a, MaxE, 0.);
                    q.r = .5 * R * R + 1e-11;
                    q.b = k == 0 ? y.x : k == 1 ? y.y : y.z;
                    for (int j = 0; j < n; j++)
                        q.a[u.e[j]] = k == 0 ? g[j].x : k == 1 ? g[j].y : g[j].z;
                }
            }
            // Intersect the projections orthogonal to each pair of axes.
            for (int j = 0; j < n; j++)
                for (int k = j + 1; k < n; k++) {
                    V dir = cross(g[j], g[k]);
                    double val = dot(y, dir), c[5], d[5];
                    double qerr = 0;
                    for (int h = 0; h < n; h++)
                        for (int p = 0; p < h; p++)
                            qerr += abs(dot(dir, cross(g[h], g[p]))) * w[u.e[h]] * w[u.e[p]];
                    double mag = sqrt(dot(dir, dir));
                    double total = min(.5 * R * R * mag, qerr + R * R * R * mag / 6) + 1.e-10;
                    for (int h = 0; h < n; h++) {
                        c[h] = dot(dir, g[h]);
                        d[h] = abs(c[h]) * w[u.e[h]];
                        total += d[h];
                    }
                    if (abs(val) > total)
                        return false;
                    for (int h = 0; h < n; h++) {
                        if (abs(c[h]) < 1.e-4)
                            continue;
                        int e = u.e[h];
                        double rem = total - d[h], r = c[h] > 0 ? val : -val;
                        I pred = I(a[e]) + ext(r - rem, r + rem) / abs(c[h]);
                        b.a[e] = cap(b.a[e], pred);
                        if (b.a[e].l > b.a[e].h)
                            return false;
                    }
                }
        }
        if (!use_global)
            return true;
        global++;
        return gauss(eq, nv * 3, ne, w, a, b.a);
    }
    static bool terminal(const Fold *x, int n) {
        cout << "terminal";
        for (int i = 0; i < n; i++)
            cout << ' ' << x[i].c.l << ' ' << x[i].c.h << ' ' << x[i].s.l << ' ' << x[i].s.h;
        cout << endl;
        return true;
    }
    // In a simple link of four triangles the unit rays, in cyclic order,
    // are (+a,0,c), (0,+b,d), (-a,0,c), (0,-b,d) up to isometry. Opposite
    // differences are nonzero and orthogonal, and both sums are along z.
    // Here cd=1/2, and consecutive signed half-fold tangents are ±ad/b
    // and ±bc/a (common sign). Keep the identity after clearing denominators.
    // It excludes nearly folded regions where the rotations lose rank.
    bool rhombi(const AngleBox &box) const {
        for (int i = 0; i < nv; ++i) {
            const auto &u = v[i];
            const auto &t = u.lut->t;
            if (t.n != 4 || t.b[0].n != 3 || t.b[1].n != 3 || t.b[2].n != 3 || t.b[3].n != 3)
                continue;
            Trig x[4];
            double w[4];
            for (int j = 0; j < 4; ++j) {
                I a = box.a[u.e[j]];
                double m = mid(a);
                x[j] = cs(m);
                w[j] = max(m - a.l, a.h - m);
            }
            for (int j = 0; j < 4; ++j) {
                int k = (j + 1) % 4;
                // Each first partial has absolute value at most one.
                double residual = x[j].s * x[k].s - .5 * x[j].c * x[k].c;
                if (abs(residual) > w[j] + w[k] + 1e-11)
                    return false;
            }
        }
        return true;
    }
    bool refine(AngleBox &b, int depth) {
        refinements++;
        if (nodes + split > limit)
            return false;
        int pick = -1;
        for (int r = 0; r < 20; r++) {
            if (orbit_mode() && !convex_orbits(b))
                return true;
            double width = 0;
            for (int i = 0; i < ne; i++)
                if (b.a[i].h - b.a[i].l > width)
                    width = b.a[i].h - b.a[i].l, pick = i;
            if (!rhombi(b))
                return true;
            if (width < 5.e-5) {
                Fold x[MaxE];
                for (int i = 0; i < ne; i++)
                    x[i] = range(b.a[i]);
                if (seed_count == 2 && !pairs(x))
                    return true;
                leaves++;
                return terminal(x, ne);
            }
            if (!contract(b, r >= 2))
                return true;
            double next = 0;
            for (int i = 0; i < ne; i++)
                next = max(next, b.a[i].h - b.a[i].l);
            if (r >= 2 && next > .92 * width)
                break;
        }
        if (depth >= 128) {
            undecided++;
            return false;
        }
        split++;
        AngleBox c = b;
        c.a[pick].h = b.a[pick].l = mid(b.a[pick]);
        return refine(b, depth + 1) && refine(c, depth + 1);
    }
    bool continuous(Box &b) {
        lifted++;
        AngleBox q;
        for (int i = 0; i < ne; i++) {
            q.a[i] = cap(b.a[i], {boundary(low(b.w[i]), N), boundary(high(b.w[i]) + 1, N)});
        }
        return refine(q, 0);
    }


    bool dfs(Box &b, Mask todo, int dep) {
        depth = max(depth, dep);
        nodes++;
        if (dep > 240) {
            undecided++;
            return false;
        }
        if (nodes + split > limit)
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
            return continuous(b);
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
    if (argc < 2 || string(argv[1]).size() != 1 || argv[1][0] < '1' || argv[1][0] > '3')
        return 1;
    const int k = argv[1][0] - '0';
    bool stream = false, replay = false;
    if (!rounding_ok())
        return 1;
    for (int i = 2; i < argc; ++i) {
        if (string(argv[i]) == "--stream")
            stream = true;
        else if (string(argv[i]) == "--replay")
            replay = true;
        else
            return 1;
    }
    Tables tables;
    do {
        Solver s(k, replay, tables);
        if (!s.read(cin))
            return 1;
        s.run();
    } while (stream && (cin >> ws).peek() != EOF);
}
