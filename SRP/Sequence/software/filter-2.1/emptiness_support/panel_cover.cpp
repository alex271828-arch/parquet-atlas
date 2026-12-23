// Outward binary64 interval cover. Only an exhausted pair of complete
// half-angle charts rejects.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>
using namespace std;
const double inf = numeric_limits<double>::infinity();
struct I {
  double l = 0, h = 0;
  I() = default;
  I(double n) : l(n), h(n) {}
  I(double a, double b) : l(a), h(b) {}
};
I ext(double l, double h) {
  if (!isfinite(l) || !isfinite(h))
    return I(-inf, inf);
  return I(nextafter(l, -inf), nextafter(h, inf));
}
I operator+(I a, I b) { return ext(a.l + b.l, a.h + b.h); }
I operator-(I a, I b) { return ext(a.l - b.h, a.h - b.l); }
I operator*(I a, I b) {
  double v[] = {a.l * b.l, a.l * b.h, a.h * b.l, a.h * b.h};
  for (auto x : v)
    if (!isfinite(x))
      return I(-inf, inf);
  return ext(*min_element(v, v + 4), *max_element(v, v + 4));
}
I operator/(I a, I b) {
  return b.l > 0 ? a * ext(1 / b.h, 1 / b.l) : I(-inf, inf);
}
I sq(I x) {
  return ext(x.l <= 0 && x.h >= 0 ? 0 : min(x.l * x.l, x.h * x.h),
             max(x.l * x.l, x.h * x.h));
}
bool apart(I x, I y) { return x.h < y.l || y.h < x.l; }
using P = array<I, 3>;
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
P operator*(P a, I b) {
  for (int i = 0; i < 3; i++)
    a[i] = a[i] * b;
  return a;
}
I norm(P a) { return sq(a[0]) + sq(a[1]) + sq(a[2]); }
I dot(P a, P b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P cross(P a, P b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
I R[128];
struct Op {
  int type, v, A, B, C, d1, d2, d3, ab, ac, bc;
  I x, y;
  vector<pair<int, int>> checks;
};
vector<Op> program;
vector<P> points;
struct Leaf {
  int sign, depth, k, visits;
};
vector<Leaf> exhausted;
I coshull, sinhull;
int visits, limit, maxsteps, vmax;
long long cells, tries;
bool extend(int i);
bool advance(int i, P p) {
  auto &op = program[i];
  for (auto [w, r] : op.checks)
    if (apart(norm(p - points[w]), R[r]))
      return false;
  points[op.v] = p;
  return extend(i + 1);
}
bool extend(int i) {
  if (i == (int)program.size() || ++visits > limit)
    return true;
  const Op &o = program[i];
  if (o.type < 2)
    return advance(
        i, {o.x, o.type ? o.y * coshull : o.y, o.type ? o.y * sinhull : I(0)});
  P a = points[o.A], u = points[o.B] - a, v = points[o.C] - a;
  if (o.type == 2)
    return advance(i, a + u * o.x + v * o.y);
  P w = cross(u, v);
  I uu = o.ab ? R[o.ab] : norm(u), vv = o.ac ? R[o.ac] : norm(v),
    uv = o.bc ? (uu + vv - R[o.bc]) * I(.5) : dot(u, v);
  I D = uu * vv - sq(uv);
  I crossD = norm(w);
  D = {max(D.l, crossD.l), min(D.h, crossD.h)};
  if (D.h < D.l || D.h < 0)
    return false;
  if (!(D.l > 0))
    return true;
  I p = (R[o.d1] - R[o.d2] + uu) * I(.5), q = (R[o.d1] - R[o.d3] + vv) * I(.5);
  I s = (p * vv - q * uv) / D, t = (q * uu - p * uv) / D,
    hsq = (R[o.d1] - s * p - t * q) / D;
  if (hsq.h < 0)
    return false;
  I z = ext(sqrt(max(0., hsq.l)), sqrt(max(0., hsq.h)));
  P base = a + u * s + v * t;
  return advance(i, base + w * z) || advance(i, base - w * z);
}
bool chart(int sign, int depth, int k) {
  if (++cells > maxsteps)
    return true;
  I t(ldexp(k, -depth), ldexp(k + 1, -depth));
  I tt = sq(t);
  coshull = ((I(1) - tt) / (I(1) + tt)) * I(sign);
  sinhull = (t * I(2)) / (I(1) + tt);
  visits = 0;
  bool ok = extend(0);
  tries += visits;
  if (!ok) {
    exhausted.push_back({sign, depth, k, visits});
    return false;
  }
  if (depth >= vmax)
    return true;
  return chart(sign, depth + 1, 2 * k) || chart(sign, depth + 1, 2 * k + 1);
}
// Cover one closed range of the dimensionless flanking-ray dot product.
I offset, scale;
bool range_possible(I x, int depth) {
  I c = (x - offset) / scale;
  c.l = max(-1., c.l);
  c.h = min(1., c.h);
  if (c.l > c.h) return false;
  I z = I(1) - sq(c);
  coshull = c;
  sinhull = ext(sqrt(max(0., z.l)), sqrt(max(0., z.h)));
  visits = 0;
  if (!extend(0)) return false;
  if (!depth) return true;
  const double mid = (x.l + x.h) / 2;
  return range_possible(I(x.l, mid), depth-1) || range_possible(I(mid, x.h), depth-1);
}

#include "cover_api.hpp"
