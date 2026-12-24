// Outward binary64 interval cover. Only an exhausted pair of complete
// half-angle charts rejects.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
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
// The driver proves the reflection hypotheses for these four input labels.
int first_cap, second_cap, triangle_tip, outer_tip;
P alternate_first;
bool matched_branch;
bool place_three(int i, P positive, P negative) {
  if (program[i].v != first_cap)
    return advance(i, positive) || advance(i, negative);
  alternate_first = negative;
  if (advance(i, positive)) return true;
  alternate_first = positive;
  return advance(i, negative);
}
P reflect(P p) { return {I(1) - p[0], p[1], p[2]}; }

bool extend(int i) {
  if (i == (int)program.size() || ++visits > limit) return true;
  const Op &o = program[i];
  if (o.v == second_cap) {
    matched_branch = true;
    if (advance(i, reflect(points[first_cap]))) return true;
    matched_branch = false;
    return advance(i, reflect(alternate_first));
  }
  if (o.v == outer_tip && matched_branch) {
    // The two cap labels are distinct and reflected. A common unit
    // neighbor lies in x=1/2. Intersect the two remaining circles there.
    P tip = points[triangle_tip], ray = points[first_cap] - tip;
    I y = ray[1], z = ray[2], w = sq(y) + sq(z);
    if (w.h < .25) return false;
    w.l = max(.25,w.l);
    I rad = w - I(.25);
    I q = ext(sqrt(max(0.,rad.l)), sqrt(max(0.,rad.h)));
    P a = {I(.5), tip[1]+(y*I(.5)-z*q)/w, tip[2]+(z*I(.5)+y*q)/w};
    P b = {I(.5), tip[1]+(y*I(.5)+z*q)/w, tip[2]+(z*I(.5)-y*q)/w};
    return advance(i,a) || advance(i,b);
  }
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
  D.l = max(0., D.l);
  if (D.h < D.l || D.h < 0)
    return false;
  I p = (R[o.d1] - R[o.d2] + uu) * I(.5), q = (R[o.d1] - R[o.d3] + vv) * I(.5);
  // The determinant of the Gram matrix of u, v and the new unit/radius
  // vector must be nonnegative, even when the first two rays are singular.
  I height_numerator = R[o.d1] * D - (sq(p) * vv + sq(q) * uu - I(2) * p * q * uv);
  if (height_numerator.h < 0)
    return false;
  if (o.d2 == o.d3 && o.ab && o.ab == o.ac) {
    // Equal anchor norms and equal radii imply p=q. Cancelling in the
    // two coefficients avoids interval dependency near parallel rays.
    I K = uu + uv;
    if (K.h <= 0 && (p.h < 0 || p.l > 0))
      return false;  // K=0 forces u=-v and hence p=0.
    if (K.l > 0) {
      I coeff = p / K;
      I h2 = R[o.d1] - I(2) * coeff * p;
      if (h2.h < 0)
        return false;
      if (D.l > 0) {
        I amp = h2 / D;
        I z = ext(sqrt(max(0., amp.l)), sqrt(max(0., amp.h)));
        P base = a + (u + v) * coeff;
        return place_three(i, base + w * z, base - w * z);
      }
    }
  }
  if (!(D.l > 0))
    return true;
  I s = (p * vv - q * uv) / D, t = (q * uu - p * uv) / D,
    hsq = (R[o.d1] - s * p - t * q) / D;
  I tight = height_numerator / sq(D);
  hsq = {max(hsq.l, tight.l), min(hsq.h, tight.h)};
  if (hsq.h < hsq.l || hsq.h < 0)
    return false;
  I z = ext(sqrt(max(0., hsq.l)), sqrt(max(0., hsq.h)));
  P base = a + u * s + v * t;
  return place_three(i,base+w*z,base-w*z);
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
#define SRP_MIRROR
#include "cover_api.hpp"
