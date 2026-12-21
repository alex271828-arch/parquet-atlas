// Solve the exact cover. Canonicalize complete maps in both senses.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <vector>
using namespace std;
constexpr int MAXD = 600;
using Cells = __uint128_t;
using Bits = array<uint64_t, 32>;
struct Tile {
  int m, openable, value, start[5], back[5], angle[5];
  Cells cells = 0;
  Bits bad{};
  int bevel = -1;
};
using Code = vector<array<int, 3>>;
struct Entry {
  vector<bool> openings;
  map<int, int> hosts;
  vector<int> sample;
  map<vector<int>,vector<int>> routes;
  int best = -1;
};
map<Code, Entry> table;
int h, f, r, g, at[MAXD];
vector<Tile> tile;
vector<Bits> col;
vector<int> solution, closed;
long long nodes, total;
// Root each traversal at a minimum label. Remember the best single host
// embedding.
void record() {
  total++;
  int D = 0, quality = 0, orig[MAXD], image[MAXD], sense = 1;
  int label[MAXD], across[MAXD], n[MAXD], o[MAXD], prev[MAXD], rev[MAXD],
      s[MAXD];
  bool flag[MAXD], available[MAXD];
  for (int i : solution) {
    auto &t = tile[i];
    quality += t.value;
    for (int j = 0; j < t.m; j++) {
      int d = D++;
      orig[d] = t.start[j];
      at[t.start[j]] = d;
      label[d] = t.angle[j];
      flag[d] = t.openable;
      available[d] = t.value != 0;
      across[d] = t.back[j];
      s[d] = (j + 1 < t.m ? d + 1 : D - t.m);
    }
  }
  for (int d = 0; d < D; d++) {
    o[d] = at[across[d]];
    n[d] = s[o[d]];
    prev[n[d]] = d;
  }
  for (int d = 0; d < D; d++) {
    assert(o[o[d]] == d);
    rev[d] = n[o[prev[d]]];
  }
  int minimum = *min_element(label, label + D);
  int number[MAXD], queue[MAXD];
  Code best(D, {10000, 0, 0}), now(D);
  bool mask[MAXD]{};
  vector<vector<int>> routes;
  for (int ori = 0; ori < 2; ori++) {
    auto next = ori ? prev : n;
    auto twin = ori ? rev : o;
    for (int start = 0; start < D; start++) {
      if (label[start] != minimum)
        continue;
      fill(number, number + D, -1);
      queue[0] = start;
      number[start] = 0;
      int tail = 1, cmp = 0;
      for (int j = 0; j < D; j++) {
        int d = queue[j], a = next[d], b = twin[d];
        if (number[a] < 0) {
          queue[tail] = a;
          number[a] = tail++;
        }
        if (number[b] < 0) {
          queue[tail] = b;
          number[b] = tail++;
        }
        now[j] = {label[d], number[a], number[b]};
        if (!cmp) {
          if (now[j] > best[j]) {
            cmp = 1;
            break;
          }
          if (now[j] < best[j])
            cmp = -1;
        }
      }
      if (cmp == 1)
        continue;
      assert(tail == D);
      if (cmp < 0) {
        best = now;
        routes.clear();
        fill(mask, mask + D, false);
        sense = ori ? -1 : 1;
        for (int j = 0; j < D; j++)
          image[j] = orig[ori ? prev[queue[j]] : queue[j]];
      }
      // Keep one alignment per host and set of available chamber darts.
      // Each tied root accounts for one alignment by the core symmetry group.
      vector<int> key{h};
      for (int j = 0; j < D; j++) {
        mask[j] |= flag[queue[j]];
        if (available[queue[j]])
          key.push_back(j);
      }
      if (key.size() > 1 || routes.empty()) {
        key.push_back(ori ? -1 : -2);
        for (int j = 0; j < D; j++)
          key.push_back(orig[ori ? prev[queue[j]] : queue[j]]);
        routes.push_back(std::move(key));
      }
    }
  }
  auto &e = table[best];
  if (e.hosts.empty()) {
    e.openings.assign(D, false);
  }
  if (quality > e.best) {
    e.best = quality;
    e.sample = {h, sense};
    e.sample.insert(e.sample.end(), image, image + D);
  }
  for (auto &v : routes) {
    auto i = v.end() - (D + 1);
    vector<int> key(v.begin(),i);
    if (!e.routes.count(key)) {
      vector<int> where(i,v.end());
      where[0] = where[0] == -1 ? -1 : 1;
      e.routes.emplace(std::move(key),std::move(where));
    }
  }
  e.hosts[h]++;
  for (int d = 0; d < D; d++)
    e.openings[d] = e.openings[d] || mask[d];
}
// Select an uncovered fine cell of minimum remaining domain, then try its
// tiles.
void run(Cells left, const Bits &allow) {
  nodes++;
  if (!left) {
    record();
    return;
  }
  int bound = 1 << 20, b = -1;
  for (int u = 0; u < 2 && bound > 1; u++) {
    auto m = (uint64_t)(left >> (64 * u));
    while (m) {
      int j = countr_zero(m) + 64 * u;
      m &= m - 1;
      int t = 0;
      for (int k = 0; k < (r + 63) / 64; k++) {
        t += popcount(allow[k] & col[j][k]);
        if (t >= bound)
          break;
      }
      if (t < bound) {
        if (!t)
          return;
        b = j;
        bound = t;
        if (t == 1)
          break;
      }
    }
  }
  for (int w = 0; w < (r + 63) / 64; w++) {
    auto m = allow[w] & col[b][w];
    while (m) {
      int i = 64 * w + countr_zero(m);
      m &= m - 1;
      auto &t = tile[i];
      int z = t.bevel;
      // A fourth triangle would complete a suppressible decagonal bevel.
      if (z >= 0 && closed[z] == 3)
        continue;
      if (z >= 0)
        closed[z]++;
      solution.push_back(i);
      Bits next;
      for (int k = 0; k < (r + 63) / 64; k++)
        next[k] = allow[k] & ~t.bad[k];
      run(left ^ t.cells, next);
      solution.pop_back();
      if (z >= 0)
        closed[z]--;
    }
  }
}
template <class V> void out(const V &v) {
  cout << "[";
  bool sep = false;
  for (int t : v) {
    if (sep)
      cout << ",";
    cout << t;
    sep = true;
  }
  cout << "]";
}
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  while (cin >> h >> f >> r >> g) {
    assert(f <= 120 && r <= 2048);
    col.assign(f, {});
    tile.assign(r, {});
    closed.assign(g, 0);
    for (auto &t : tile) {
      cin >> t.m >> t.openable >> t.value;
      for (int j = 0; j < t.m; j++)
        cin >> t.start[j] >> t.back[j] >> t.angle[j];
    }
    for (int j = 0; j < g; j++)
      for (int k = 0; k < 4; k++) {
        int a;
        cin >> a;
        tile[a].bevel = j;
      }
    for (int i = 0; i < r; i++) {
      auto &t = tile[i];
      int a, b;
      cin >> a;
      while (a--) {
        int j;
        cin >> j;
        t.cells |= Cells(1) << j;
        col[j][i / 64] |= uint64_t(1) << (i % 64);
      }
      cin >> b;
      while (b--) {
        int j;
        cin >> j;
        t.bad[j / 64] |= uint64_t(1) << (j % 64);
      }
    }
    Bits all;
    all.fill(~uint64_t(0));
    nodes = total = 0;
    run((Cells(1) << f) - 1, all);
    cerr << h << " " << r << " " << nodes << " " << total << " " << table.size()
         << "\n";
  }
  ofstream paths("routes.jsonl");
  for (auto &[a, e] : table) {
    paths << "[";
    bool first = true;
    for (auto &[key, where] : e.routes) {
      if (!first) paths << ",";
      first = false;
      paths << "[[" << key[0];
      for (int j = 1; j < key.size(); j++) paths << "," << key[j];
      paths << "],[" << where[0];
      for (int j = 1; j < where.size(); j++) paths << "," << where[j];
      paths << "]]";
    }
    paths << "]\n";
    cout << "[[";
    for (int j = 0; j < a.size(); j++) {
      if (j)
        cout << ",";
      out(a[j]);
    }
    cout << "],";
    vector<int> cuts;
    vector<bool> seen(a.size(), false);
    int id = 0;
    for (int j = 0; j < a.size(); j++)
      if (!seen[j]) {
        if (e.openings[j])
          cuts.push_back(id);
        id++;
        int u = j;
        do {
          assert(!seen[u]);
          seen[u] = true;
          assert(e.openings[u] == e.openings[j]);
          u = a[a[u][2]][1];
        } while (u != j);
      }
    out(cuts);
    cout << ",[";
    bool sep = false;
    for (auto [h, n] : e.hosts) {
      if (sep)
        cout << ",";
      cout << "[" << h << "," << n << "]";
      sep = true;
    }
    cout << "],";
    out(e.sample);
    cout << "]\n";
  }
}
