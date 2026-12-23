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
    if (limit && nodes + split > limit)
        return false;
    int pick = -1;
    for (int r = 0; r < 20; r++) {
        if (orbit_mode() && !convex_orbits(b))
            return true;
        double width = 0;
        for (int i = 0; i < ne; i++)
            if (b.a[i].h - b.a[i].l > width)
                width = b.a[i].h - b.a[i].l, pick = i;
        if (refined_mode && !rhombi(b))
            return true;
        if (width < (refined_mode ? 5.e-5 : 2.e-8)) {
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
    if (depth >= (refined_mode ? 128 : 48)) {
        undecided++;
        return false;
    }
    split++;
    AngleBox c = b;
    c.a[pick].h = b.a[pick].l = mid(b.a[pick]);
    return refine(b, depth + 1) && refine(c, depth + 1);
}
bool continuous(Box &b, int) {
    lifted++;
    AngleBox q;
    for (int i = 0; i < ne; i++) {
        q.a[i] = cap(b.a[i], {boundary(low(b.w[i]), N), boundary(high(b.w[i]) + 1, N)});
    }
    return refine(q, 0);
}
