// Isolated rectangle at d=3, four unit-cost corners. See README.md.
// Extension of ../../rectangles/collar.cpp, including the original positive control.
#include <algorithm>
#include <cstdlib>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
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
// At a reference polygon compare the actual folds with the reference.
// 0,1,2 encode less, equal, greater. Keep all entries with support
// in at least one pattern permitted by the spherical sign lemma.
using Label = array<int, 5>;
map<string, vector<Label>> refs;
vector<Label> pats[6];
int avail[7][3];
bool compatible_signs(Star &t) {
    int n = t.n();
    for (auto ref : refs[t.w]) {
        int m[5] = {}, possible[5] = {};
        for (int i = 0; i < n; i++)
            for (int j = 0; j < 3; j++)
                if (avail[ref[i]][j] & t.a[i].mask) m[i] |= 1 << j;
        for (auto pat : pats[n]) {
            bool ok = true;
            for (int i = 0; i < n; i++)
                if (!(m[i] >> pat[i] & 1)) {
                    ok = false;
                    break;
                }
            if (ok)
                for (int i = 0; i < n; i++)
                    possible[i] |= avail[ref[i]][pat[i]];
        }
        for (int i = 0; i < n; i++)
            if (!(t.a[i].mask &= possible[i])) return false;
    }
    return true;
}
void make_signs() {
    for (int j = 0; j < 7; j++)
        for (int k = 1; k < 14; k++)
            avail[j][(k > 2 * j) - (k < 2 * j) + 1] |= 1 << k;
    for (int n = 3; n <= 5; n++)
        for (int k = 0; k < 243; k++) {
            int r = k, changes = 0, first = 1, last = 1;
            Label l{};
            for (int i = 0; i < n; i++) {
                l[i] = r % 3;
                r /= 3;
                if (l[i] == 1) continue;
                if (first == 1)
                    first = l[i];
                else
                    changes += last != l[i];
                last = l[i];
            }
            if (!r && (first == 1 || changes + (first != last) >= 4)) pats[n].push_back(l);
        }
    auto add = [](string w, Label l) {
        int n = w.size();
        for (int i = 0; i < n; i++)
            for (int d : {1, -1}) {
                string v;
                Label f{};
                for (int j = 0; j < n; j++) {
                    int z = (i + d * j + n) % n;
                    v += w[z];
                    f[j] = l[(z + (d < 0)) % n];
                }
                auto &a = refs[v];
                if (find(a.begin(), a.end(), f) == a.end()) a.push_back(f);
            }
    };
    // 0 zero, 1 y, 2 X/2, 3 x, 4 Y, 5 X, 6 90-X/2
    add("4336", {6, 2, 5, 5});
    add("43333", {6, 2, 5, 5, 0});
    add("33333", {5, 5, 5, 5, 5});
    add("566", {4, 4, 5});
    add("5336", {4, 4, 0, 5});
    add("5363", {1, 4, 3, 5});

    add("53333", {1, 4, 3, 0, 5});
    add("53333", {4, 4, 0, 5, 0});
    bound[0] = 1;
    bound[5] = div1(root(5), 3);
    bound[2] = root((1 + bound[5]) * I(S / 2, S / 2));
    bound[6] = root(1 - sq(bound[2]));
    Star a{"566", {}};
    if (!solve(a)) throw runtime_error("566");
    bound[4] = a.a[0].c;
    Star b{"3635", {from(bound[4])}};
    if (!solve(b)) throw runtime_error("3635");
    bound[1] = b.a[3].c;
    bound[3] = b.a[1].c;
    for (int i = 1; i < 7; i++)
        if (bound[i - 1].l <= bound[i].u || !bound[i].ok())
            throw runtime_error("unordered thresholds");
    enabled = true;
}

bool works(char a, char b) {
    return !b || a == b || ((a == '3' || a == '6') && (b == '3' || b == '6'));
}
vector<Star> menu[2], rectangle_stars, allstars;
void init() {
    setup();
    set<string> ww;
    vector<string> menu_words={"33333","53333","5336","5363","5633","566",
                               "5353","5533","555","556"};
    for(string w:{"356","365","366","3336","5333","553"}) {
        const char *only=getenv("ONLY");
        if (!only || only==w || (string(only)=="356" && w=="365"))
            menu_words.push_back(w);
    }
    for(const auto &w:menu_words)
        for (size_t i=0;i<w.size();++i) ww.insert(w.substr(i)+w.substr(0,i));
    for(auto w:ww)allstars.push_back(Star{w,{}});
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
            if (solve(z) && test(z)) return true;
        }
    return false;
}

int exc(const Star &s) {
    if(s.w=="33333"||s.w.find('4')!=string::npos)return 0;
    int sum=0;for(char c:s.w) sum+= c=='3'?1:2;
    return sum<6;
}
bool follow(Star, Star, int);
// The x end of the tested edge has an acute sector. Complete this face.
// Continue across every remaining side except the next one at x. Pass
// its new endpoint to next, which chooses how to continue at that side.
template <class Next> bool advance_face(const Star &x, const Star &y, int depth, Next next) {
    char b = y[0], j = x[1], k = y[-1];
    if (x[0] != '3' || !works('3', b)) return false;
    bool rx = x.w.find('4') != string::npos, ry = y.w.find('4') != string::npos;
    if (rx && ry && x[-1] != '4') return false;
    // If this face touches R already, permit another R vertex only
    // along a common side. With no contact, permit all R corners.
    bool withX = (j == '4' || !(rx || ry)), withY = (k == '4' || !(rx || ry));
    A g = x.a[1], h = y.a[0];
    auto cross = [&](Star l, Star r) { return follow(l.rot(1), r.rot(-1), depth); };
    if (b == '3' &&
        any_star('3', j, k, g, h, withX || withY, [&](Star z) { return exc(x)+exc(y)+exc(z)<=1 && cross(z, y) && next(z); }))
        return true;
    // Quadrangle xycd. Solve an obtuse corner first.
    auto quad = [&](Star d, Star c) { return exc(x)+exc(y)+exc(d)+exc(c)<=1 && cross(d, c) && cross(c, y) && next(d); };
    if (any_star('6', j, 0, g, {}, withX, [&](Star d) {
            return any_star(b == '3' ? '6' : '3', d[1], k, d.a[1], h, withY,
                            [&](Star c) { return quad(d, c); });
        }))
        return true;
    if (b == '6' && any_star('6', k, 0, h, {}, withY, [&](Star c0) {
            auto c = c0.mir();
            return any_star('3', j, c[-1], g, c.a[0], withX, [&](Star d) { return quad(d, c); });
        }))
        return true;
    return false;
}
// The edge is ray 0 at x, ray 1 at y. The tested face is sector 0 at both.
bool follow(Star x, Star y, int dep) {
    char a = x[0], b = y[0];
    if (!works(a,b)||exc(x)+exc(y)>1) return false;
    if (x.w.find('4') != string::npos && y.w.find('4') != string::npos && a != '4' && x[-1] != '4')
        return false;
    if (!dep || a == '4' || a == '5' || (a == '6' && b == '6')) return true;
    if (a == '6') return follow(y.mir(), x.mir(), dep);
    return advance_face(x, y, dep - 1,
                        [&](Star z) { return follow(x.rot(1), z.rot(-1), dep - 1); });
}
using Cell = array<I, 4>;
using Collar = array<Star, 4>;
array<string, 4> words;
vector<int> pivots;
long long nodes, sign_tests, budget;
int deepest;

// The i-th variable is the incoming fold at corner i. Narrow shared
// edges in both directions. Any finite number of sweeps is safe.
bool links(Cell &b, Collar &v) {
    for (int i = 0; i < 4; i++)
        v[i] = Star{words[i], {from(b[i]), from(b[(i + 1) % 4])}};
    auto share = [&](int i) {
        return v[(i + 3) % 4].a[1].meet(v[i].a[0]) && v[(i + 1) % 4].a[0].meet(v[i].a[1]);
    };
    for (int round = 0; round < 2; round++)
        for (int k = 0; k < 8; k++) {
            int i = k < 4 ? k : 7 - k;
            if (v[i].n() == 5) continue;
            Star s = k < 4 ? v[i] : v[i].mir();
            if (!solve(s)) return false;
            v[i] = k < 4 ? s : s.mir();
            if (!share(i)) return false;
        }
    for (int round = 0; round < 4; round++)
        for (int i = 0; i < 4; i++)
            if (!solve(v[i]) || !share(i)) return false;
    for (int i = 0; i < 4; i++)
        b[i] = v[i].a[0].c;
    return true;
}
bool require_shared=false;
// At the unique exceptional vertex 553, follow the edge between the two
// pentagons. A 5335 opposite end must continue across its opposite crease.
// The five-acute apex cannot receive that crease by the rhombus argument.
bool shared_u(int depth){
    Star u{"535",{}};
    if(!solve(u))return true;
    // Follow the shared 55 edge of the unique off-R vertex 553.
    for(auto a:allstars)if(!exc(a)&&a[0]=='5'&&a[-1]=='5'&&a.a[0].meet(u.a[0])&&solve(a)){
        if(a.w!="5335")return true;
        auto x=a.rot(2);
        for(auto y:allstars){
            if(y.w=="33333"||exc(y)||!works(y[0],'3')||!works(y[-1],'3')||!y.a[0].meet(x.a[0])||!solve(y))continue;
            if(follow(x,y.rot(-1),depth)&&follow(y,x.rot(-1),depth))return true;
        }
        for(auto y:rectangle_stars){
            if(!works(y[0],'3')||!works(y[-1],'3')||!y.a[0].meet(x.a[0])||!solve(y))continue;
            if(follow(x,y.rot(-1),depth)&&follow(y,x.rot(-1),depth))return true;
        }
    }
    for(auto a:rectangle_stars)if(a[0]=='5'&&a[-1]=='5'&&a.a[0].meet(u.a[0])&&solve(a))return true;
    return false;
}
bool possible(const Collar &v, int depth) {
    rectangle_stars.clear();
    for (const auto &a : v)
        for (int j = 0; j < a.n(); j++)
            for (int d : {1, -1})
                rectangle_stars.push_back(a.rot(j, d));
    if(require_shared&&!shared_u(depth))return false;
    for (int i = 0; i < 4; i++)
        if (!follow(v[i].rot(1), v[(i + 1) % 4].rot(-1), depth)) return false;
    return true;
}

// Near a limiting configuration an interval can straddle an equality
// forever. Branch on exact angular cells and repeat the very same test.
bool sign_branches(Collar v) {
    for (int round = 0; round < 4; round++)
        for (int i = 0; i < 4; i++) {
            if (!compatible_signs(v[i])) return false;
            auto &m = v[i].a[0].mask;
            auto &n = v[(i + 3) % 4].a[1].mask;
            m &= n;
            n = m;
            if (!n) return false;
        }
    for (auto &a : v)
        for (int j = 0; j < a.n(); j++) {
            int d = a.a[j].mask;
            if (d & (d - 1)) {
                for (int k = 1; k < 14; k++)
                    if (d >> k & 1) {
                        a.a[j].mask = 1 << k;
                        if (sign_branches(v)) return true;
                    }
                return false;
            }
        }
    return possible(v, 6);
}

// Choose one variable on each chain between successive five-ray links.
// Three-ray links fix their incident folds. If all corners have degree
// four choose the first edge. These choices only affect where to bisect.
void choose_pivots() {
    pivots.clear();
    bool cycle = true;
    for (int i = 0; i < 4; i++)
        if (words[i].size() != 4) {
            cycle = false;
            int j = (i + 1) % 4;
            while (j != i && words[j].size() == 4)
                j = (j + 1) % 4;
            if (words[i].size() == 5 && words[j].size() == 5) pivots.push_back((i + 1) % 4);
        }
    if (cycle) pivots.push_back(0);
}
enum Result { excluded, unresolved, stopped };
Result visit(Cell x, int level) {
    if (nodes >= budget) return stopped;
    nodes++;
    deepest = max(level, deepest);
    Collar v;
    if (!links(x, v)) return excluded;
    int dim = pivots.size();
    int depth = dim ? min(6, 2 + level / (3 * dim)) : 6;
    if (!possible(v, depth)) return excluded;
    int j = -1;
    Int width = 0;
    for (int k : pivots)
        if (x[k].u - x[k].l > width) {
            width = x[k].u - x[k].l;
            j = k;
        }
    if (level >= 40 || width < 10) {
        sign_tests++;
        return sign_branches(v) ? unresolved : excluded;
    }
    Cell y = x;
    x[j].u = y[j].l = (x[j].l + x[j].u) / 2;
    auto left = visit(x, level + 1);
    return left == excluded ? visit(y, level + 1) : left;
}
// Four 43333 corners. Select a side of largest exterior fold.
// A ray at its endpoint U has consecutive folds rho,p on sector 0.
// S is the other end of p. Its sector 0 faces the chosen side too.
using Triple = array<I, 3>;
// t=tan(fold/4) ranges from 0 to 1. Enclose the cosine using monotonicity.
A quarter(I t) {
    auto c = [](Int k) {
        I a = sq(I(k, k));
        return 2 * sq(div1(1 - a, 1 + a)) - 1;
    };
    return from(I(c(t.u).l, c(t.l).u));
}
// Read two faces around a triangle tip S with five acute sectors.
// The last ray reaches X. Its orientation is reversed in the other walk.
template <class Test> bool around(Star s, Star u, int depth, Test test) {
    Star x = s.rot(4, -1), y = u.rot(1, -1);
    return advance_face(x, y, depth - 1,
                        [&](Star d) { return advance_face(x.rot(1), d.rot(-1), depth - 2, test); });
}
bool close_tip(const Star &u, const Star &s, const Star &v, int depth) {
    // If both angles U S X and V S X and both transverse angles at U,V
    // are at least 90 degrees, X cannot be a corner of R.
    bool off = u.a[0].c.l >= 0 && s.a[2].c.l > S / 3 && s.a[4].c.l > S / 3;
    return around(s, u, depth, [&](Star a) {
        if (off && a.w.find('4') != string::npos) return false;
        return around(s.mir(), v, depth, [&](Star b) {
            if (a.n() != b.n()) return false;
            for (int i = 0; i < a.n(); i++)
                if (a[i] != b[-1 - i] || !b.a[(b.n() - i) % b.n()].meet(a.a[i])) return false;
            return solve(b);
        });
    });
}
bool side_possible(const string &w, Triple t, int depth) {
    Star s{w, {quarter(t[0]), quarter(t[1])}};
    if (!solve(s)) return false;
    A rho = quarter(t[2]);
    A range = from(I(rho.c.l, S));
    Star r{"43333", {range, range}};
    rectangle_stars.clear();
    for (int i = 0; i < 5; i++)
        rectangle_stars.push_back(r.rot(i));
    Star u{"33334", {rho, s.a[0]}};
    if (!u.a[4].meet(range) || !solve(u)) return false;
    if (w[0] == '6') return follow(u.rot(1), s.rot(-1), depth) && follow(s, u, depth);
    // For a triangle the common third corner gives the leg at V as well.
    Star v{"33334", {rho, s.a[1]}};
    if (!v.a[4].meet(range) || !solve(v)) return false;
    if (!follow(u.rot(1), s.rot(-1), depth) || !follow(v.rot(1), s.mir().rot(-1), depth))
        return false;
    return w != "33333" || depth < 4 || close_tip(u, s, v, depth);
}
Result side_visit(const string &w, Triple t, int level = 0) {
    if (nodes >= budget) return stopped;
    ++nodes;
    deepest = max(level, deepest);
    if (!side_possible(w, t, min(7, 2 + level / (3 * (int(w.size()) - 2))))) return excluded;
    // S needs deg(S)-3 consecutive folds. U needs only rho in addition.
    int j = 2;
    for (int k = 0; k < int(w.size()) - 3; k++)
        if (t[k].u - t[k].l >= t[j].u - t[j].l) j = k;
    if (level >= 60 || t[j].u - t[j].l < 2) return unresolved;
    Triple y = t;
    t[j].u = y[j].l = (t[j].u + t[j].l) / 2;
    auto left = side_visit(w, t, level + 1);
    return left == excluded ? side_visit(w, y, level + 1) : left;
}

int main(int argc, char **argv) {
    if (argc != 2 && (argc != 3 || string(argv[2]) != "--side"))
        throw runtime_error("supply a box budget per collar");
    budget = stoll(argv[1]);
    init();
    make_signs();
    // Positive control. Two opposite short bases, with flank angle X/2.
    words = {"4336", "4633", "4336", "4633"};
    Cell sample = {bound[6], bound[2], bound[6], bound[2]};
    Collar v;
    if (!links(sample, v) || !possible(v, 6) || !sign_branches(v))
        throw runtime_error("positive control failed");
    require_shared = getenv("ONLY") && string(getenv("ONLY"))=="553";
    if (argc == 3) {
        string w;
        while (cin >> w) {
            nodes = deepest = 0;
            if (w.size() < 3 || w.size() > 5 || w.find_first_not_of("356") != string::npos)
                throw runtime_error("bad tip");
            auto result = side_visit(w, {unit, unit, unit});
            cout << w << " "
                 << (result == excluded  ? "excluded"
                     : result == stopped ? "budget"
                                         : "open")
                 << " " << nodes << " " << deepest << endl;
        }
        return 0;
    }
    while (cin >> words[0]) {
        for (int j = 1; j < 4; j++)
            if (!(cin >> words[j])) throw runtime_error("incomplete collar");
        for (const auto &w : words)
            if (w.size() < 3 || w.size() > 5 || w[0] != '4' ||
                w.find_first_not_of("356", 1) != string::npos)
                throw runtime_error("bad star");
        choose_pivots();
        nodes = deepest = sign_tests = 0;
        Result result = visit({one, one, one, one}, 0);
        for (const auto &w : words)
            cout << w << " ";
        cout << (result == excluded  ? "excluded"
                 : result == stopped ? "budget"
                                     : "open")
             << " " << nodes << " " << deepest << " " << sign_tests << endl;
    }
    return 0;
}
