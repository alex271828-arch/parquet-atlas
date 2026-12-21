#include <cstdint>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
namespace dy {
#include "dyadic.hpp"
bool compatible_signs(Star &) { return true; }
constexpr int max_words=320;
static string chars[max_words];
#include "compare.hpp"
} // namespace dy
using dy::A;
using dy::I;
using dy::Int;
using dy::one;
constexpr int N = 610, M = 2048;
int grid(int k) { return k == 6 ? 3 : k; }
int key(int j, int k) { return 16 * grid(j) + grid(k); }
struct Face {
  int m, A, e[5], k[5], q[5];
  string w;
  I init[5];
} T[M];
int nt, rev[M], O[N], S[N], K[N], E[N], nd, pairs_[N], np, id[N], face0[N];
vector<int> use[M];
long long calls, out, tried, split, metric;
struct Edge {
  int i, q;
};
using Hole = vector<Edge>;
using Patch = vector<Hole>;
int mod = 30;
bool gap[361][256][256];
bool overlaps(I a, I b) { return a.l <= b.u && b.l <= a.u; }
bool merge(I &a, I b) {
  a = dy::cap(a, b);
  return a.ok();
}
I x[N];
#if defined(FAST) && !defined(HYBRID)
constexpr Int slop = dy::S / 20000;
#else
constexpr Int slop = dy::S / 1000000;
#endif
constexpr Int unit = dy::S;
bool compareBounds(Face &t,I *x){
  if(t.m==3)return true;
  dy::A y[5];
  for(int j=0;j<t.m;j++)y[j]=A(x[j]);
  if(!dy::comp::bound(int(&t-T),t.m,y))return false;
  for(int j=0;j<t.m;j++)x[j]=y[j].c;
  return true;
}
bool solve(Face &t, I *x) {
  
  if(!compareBounds(t,x))return false;
  // Wall b enters polar sector b+1. A skipped pivot only loses pruning.
  for (int j = 0; j < t.m; j++) {
    if (x[j].u - x[j].l > unit * 99 / 50 && t.m == 5)
      continue;
    dy::Star h{t.w, {}};
    for (int a = 0; a < t.m; a++) {
      int b = (a + j) % t.m;
      h.w[a] = t.w[(b + 1) % t.m];
      h.a[a] = A(x[b]);
      if (!h.a[a].tighten())
        return false;
    }
    if (!dy::solve(h))
      return false;
    for (int a = 0; a < t.m; a++) {
      int b = (a + j) % t.m;
      x[b] = h.a[a].c;
    }
  }
  return true;
}
bool narrow(int old, int n) {
  for (int j = old; j < nd; j++)
    x[j] = T[id[j]].init[j - face0[j]];
  bool modified = true;
  for (int it = 0; it < n && modified; it++) {
    modified = false;
    for (int d = 0; d < nd;) {
      Face &t = T[id[d]];
      for (int i = d; i < d + t.m; i++)
        if (O[i] >= 0 && !merge(x[i], x[O[i]]))
          return false;
      if (!solve(t, x + d))
        return false;
      for (int i = d; i < d + t.m; i++)
        if (O[i] >= 0) {
          I &b = x[O[i]];
          modified |= x[i].l - b.l > slop || b.u - x[i].u > slop;
          if (!merge(b, x[i]))
            return false;
        }
      d += t.m;
    }
  }
  return true;
}
void init() {
  dy::setup();
  dy::ang[8]=dy::from(-dy::root(2)*I(unit/2,unit/2));
  dy::ang[10]=dy::from(-(1+dy::root(5))*I(unit/4,unit/4));
  cin >> nt;
  for (int i = 0; i < nt; i++) {
    Face &t = T[i];
    cin >> t.w;
    t.m = t.w.size();
    assert(i<dy::max_words);
    dy::chars[i]=t.w.substr(1)+t.w.substr(0,1);
    t.A = 360;
    for (int j = 0; j < t.m; j++) {
      t.k[j] = t.w[j] - '0';
      t.q[j] = 360 / t.k[j];
      t.A += t.q[j] - 180;
      t.init[j] = one;
    }
    for (int j = 0; j < t.m; j++) {
      int a = t.k[j], b = t.k[(j + 1) % t.m];
      t.e[j] = key(a, b);
      rev[t.e[j]] = key(b, a);
      gap[0][t.e[j]][t.e[j]] = true;
    }
    
    for(int j=0;j<t.m && t.m>=4;j++){
      auto a=dy::sector(t.w[j]), b=dy::sector(t.w[(j+1)%t.m]);
      auto D=dy::div1(a.c*b.c-I(unit/2,unit/2),a.s*b.s);
      t.init[j].l=max(t.init[j].l,D.l);
    }
    if (t.m <= 4) {
      for (int b = 0; b < 5; b++)
        assert(solve(t, t.init));
    }
    use[t.e[0]].push_back(i);
    mod = min(mod, t.A);
  }
  // Fill a gap of size a between two prescribed endpoint types.
  for (int a = 1; a <= 360; a++)
    for (int i = 0; i < nt; i++) {
      Face &t = T[i];
      int h = a - t.q[0];
      if (h < 0)
        continue;
      for (int j = 0; j < 256; j++)
        if (gap[h][rev[t.e[t.m - 1]]][j])
          gap[a][t.e[0]][j] = true;
    }
}
