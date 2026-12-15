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
I cap(I a, I b) { return {max(a.l, b.l), min(a.u, b.u)}; }
I operator-(I a) { return {-a.u, -a.l}; }
I operator+(I a, I b) { return {a.l + b.l, a.u + b.u}; }
I operator-(I a, I b) { return a + (-b); }
I operator*(I a, I b) {
    Wide x = Wide(a.l) * b.l, y = Wide(a.l) * b.u, z = Wide(a.u) * b.l, w = Wide(a.u) * b.u;
    return {Int(min({x, y, z, w}) >> bits), Int((max({x, y, z, w}) + S - 1) >> bits)};
}
I sq(I x) { return cap(x * x, {0, 32 * S}); }
Int isqrt(Int a) {
    Wide h = Wide(max(Int(0), a)) * S;
    Int t = Int(sqrt(double(h)));
    while (Wide(t) * t > h)
        --t;
    while (Wide(t + 1) * (t + 1) <= h)
        ++t;
    return t;
}
I root(I x) { return {isqrt(x.l), isqrt(x.u) + 1}; }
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
I bound[7];
bool enabled = false;
struct A {
    // Number the angular cells in increasing order. Bit 2i is equality at
    // bound i, the intervening odd bits are open intervals. Omit zero.
    int mask = (1 << 14) - 2;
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
        if (enabled) {
            for (int i = 1; i <= 6; i++) {
                if (c.u < bound[i].l) mask &= ~((1 << (2 * i + 1)) - 1);
                if (c.l > bound[i].u) mask &= ((1 << (2 * i)) - 1);
            }
        }
        return c.ok() && mask;
    }
    bool meet(A t) {
        mask &= t.mask;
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
A sector(char ch) { return ang[ch - '0']; }
I diagonal(A a, A b, A g) { return a.c * b.c - a.s * b.s * g.c; }
A opp(A x, A y, I d) { return A(div1(x.c * y.c - d, x.s * y.s)); }
// The endpoint angle is the sum of angles on both sides of a diagonal.
// (p,sp) and (q,sq0) are their cosines and sines scaled by sin(diagonal).
// The fold is the supplement. Here d is the cosine of the diagonal.
A endangle(I p, I sp, A x, A y, A w, I d) {
    I z = 1 - sq(d);
    I q = div1(y.c - x.c * d, x.s);
    I sq0 = y.s * w.s;
    // Also use tan(fold/2)=(p+q)/(sp+sq0). Both sums are positive.
    I t = p + q, h = sp + sq0;
    if (t.u <= 0 || h.u <= 0) return A(I(1, 0));
    t.l = max(Int(0), t.l);
    h.l = max(Int(0), h.l);
    I a = sq(h), b = sq(t);
    auto co = [](Int a, Int b, bool upper) {
        if (a + b == 0) return upper ? S : -S;
        I d = div1(I(a - b, a - b), I(a + b, a + b));
        return upper ? d.u : d.l;
    };
    return {cap(div1(sp * sq0 - p * q, z), I(co(a.l, b.u, false), co(a.u, b.l, true))),
            cap(div1(sp * q + p * sq0, z), div1(2 * t * h, a + b))};
}
I one_sine(A a, A b, A g, A h) { return (a.c * b.s + a.s * b.c * g.c) * h.s + a.s * g.s * h.c; }
bool compatible_signs(Star &);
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
    return !enabled || compatible_signs(t);
}
