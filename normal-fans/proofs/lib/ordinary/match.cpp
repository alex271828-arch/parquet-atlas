#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
using Vec = vector<int>;
const int N = 610;
constexpr int TICKS = 720*7*11; // includes orders 14 and 22 of two-cut models

using Bits = bitset<N>;
struct Net {
  string name;
  int m, F;
  Vec k, n, o, roots, owner;
  array<int,11> demand{},supply{};
  // A constant old star needs a full regular substar in its new node.
  // For a variable old star impose no restriction in this fast pretest.
  bool covers(const Net& a) const {
    for(int j:{3,4,5,6,8,10})if(a.demand[j]>supply[j])return false;
    return true;
  }
  vector<Vec> ring, tiles, paths;
  vector<Bits> ends;
  vector<array<int, 31>> turn;
  void read() {
    n.resize(m);
    k.resize(m);
    o.resize(m);
    owner.resize(m, -1);
    for (int d = 0; d < m; d++) {
      cin >> k[d] >> n[d] >> o[d];
      assert(TICKS % k[d] == 0);
    }
    for (int d = 0; d < m; d++)
      if (owner[d] < 0) {
        Vec row;
        int u = d, j = roots.size(), tot = 0;
        do {
          row.push_back(u);
          owner[u] = j;
          tot += TICKS / k[u];
          u = n[u];
        } while (u != d);
        assert(tot == TICKS);
        roots.push_back(d);
        ring.push_back(row);
      }
    F = m / 2 + 2 - roots.size();
    Bits marked;
    for (int d = 0; d < m; d++)
      if (!marked[d]) {
        Vec row;
        int u = d;
        do {
          row.push_back(u);
          marked.set(u);
          u = n[o[u]];
        } while (u != d);
        tiles.push_back(row);
      }
    assert(F == int(tiles.size()));
  }
  void init(int sign) {
    turn.resize(m);
    for (int d = 0; d < m; d++)
      turn[d].fill(-1);
    for (int d = 0; d < m; d++) {
      int e = d, t = 0;
      while (t < TICKS/2) {
        e = n[e];
        t += TICKS / k[e];
        if (t <= TICKS/2 && TICKS % t == 0)
          turn[sign > 0 ? d : e][TICKS / t] = sign > 0 ? e : d;
      }
    }
    ends.assign(m, Bits());
    paths.assign(m, Vec());
    for (int d = 0; d < m; d++) {
      int e = d;
      while (e >= 0 && !ends[d].test(o[e])) {
        ends[d].set(o[e]);
        paths[d].push_back(o[e]);
        e = turn[o[e]][2];
      }
    }
  }
};
struct Match {
  const Net &a, &b;
  vector<Bits> ok;
  // Return first empty depth. If no local obstruction, preserve rows.
  Bits visited;
  int entry[5] = {};
  void develop(const Vec &w, int j, int d, vector<Bits> &hit) {
    int v = (j + 1) % w.size(), u = w[v];
    entry[j] = d;
    visited.set(b.owner[d]);
    int count = 0;
    for (int h : b.paths[d]) {
      int t = b.turn[h][a.k[u]];
      bool end = (v == 0 && t == entry[0]);
      if (visited[b.owner[h]] && !end)
        break;
      if (t >= 0 && ok[u][t]) {
        if (v)
          develop(w, v, t, hit);
        else if (end) {
          for (int i = 0; i < int(w.size()); i++)
            hit[w[i]].set(entry[i]);
        }
      }
      if (end)
        break;
      visited.set(b.owner[h]);
      count++;
    }
    for (int i = 0; i < count; i++)
      visited.reset(b.owner[b.paths[d][i]]);
    visited.reset(b.owner[d]);
  }
  int propagate() {
    int m = a.m;
    ok.assign(m, Bits());
    bool empty = false;
    for (auto &r : a.ring) {
      for (int e = 0; e < b.m; e++) {
        int t = e;
        for (int d : r) {
          t = b.turn[t][a.k[a.n[d]]];
          if (t < 0)
            break;
        }
        if (t < 0)
          continue;
        assert(t == e);
        for (int d : r) {
          ok[d].set(t);
          t = b.turn[t][a.k[a.n[d]]];
        }
      }
      if (ok[r[0]].none()) {
        empty = true;
        break;
      }
    }
    if (empty)
      return 0;
    for (int h = 1;; h++) {
      bool drop = false;
      vector<Bits> updated = ok, hit(m);
      for (auto &w : a.tiles) {
        for (int e = 0; e < b.m; e++)
          if (ok[w[0]][e])
            develop(w, 0, e, hit);
        if (hit[w[0]].none())
          return h;
      }
      for (auto &r : a.ring) {
        for (int e = 0; e < b.m; e++)
          if (ok[r[0]][e]) {
            int t = e;
            bool supported = true;
            for (int d : r) {
              if (!hit[d][t]) {
                supported = false;
                break;
              }
              t = b.turn[t][a.k[a.n[d]]];
            }
            if (!supported) {
              t = e;
              for (int d : r) {
                updated[d].reset(t);
                t = b.turn[t][a.k[a.n[d]]];
              }
              drop = true;
            }
          }
        if (updated[r[0]].none())
          return h;
      }
      if (!drop)
        return -1;
      swap(updated, ok);
    }
  }
  Vec x;
  vector<int> used;
  int calls;
  bool assign(int j, int e) {
    for (int d : a.ring[j]) {
      x[d] = e;
      e = b.turn[e][a.k[a.n[d]]];
    }
    return true;
  }
  bool resolve(int count) {
    calls++;
    if (count == int(a.ring.size()))
      return true;
    int j = -1, weight = 100000;
    for (int t = 0; t < int(a.ring.size()); t++) {
      int d = a.roots[t];
      if (x[d] >= 0)
        continue;
      int cost = int(ok[d].count());
      for (int q : a.ring[t])
        if (x[a.o[q]] >= 0)
          cost -= N;
      if (cost < weight) {
        j = t;
        weight = cost;
      }
    }
    int root = a.roots[j];
    for (int e = 0; e < b.m; e++)
      if (ok[root][e] && !used[b.owner[e]]) {
        Vec taken{b.owner[e]};
        bool good = true;
        assign(j, e);
        for (int d : a.ring[j]) {
          int aim = x[a.o[d]];
          if (aim < 0)
            continue;
          if (!b.ends[x[d]][aim]) {
            good = false;
            break;
          }
          int t = b.o[x[d]];
          while (t != aim) {
            int z = b.owner[t];
            if (used[z] || find(taken.begin(), taken.end(), z) != taken.end()) {
              good = false;
              break;
            }
            taken.push_back(z);
            t = b.o[b.turn[t][2]];
          }
          if (!good)
            break;
        }
        if (good) {
          for (int u : taken)
            used[u] = 1;
          if (resolve(count + 1))
            return true;
          for (int u : taken)
            used[u] = 0;
        }
        for (int d : a.ring[j])
          x[d] = -1;
      }
    return false;
  }
  bool solve() {
    x.assign(a.m, -1);
    used.assign(b.roots.size(), 0);
    calls = 0;
    return resolve(0);
  }
};

// A refinement strictly increases chamber count. Visit larger realized
// drawings first. An omitted host has itself been placed in an earlier one.
// Open metrics can be queried as sources only. Misses prove nothing here.
int main() {
    ios::sync_with_stdio(false);
    vector<Net> maps;
    vector<int> type,order;
    for(int kind;cin>>kind;) {
        Net a;
        cin>>a.name>>a.m;
        assert(a.m>0 && a.m<N);
        a.read();order.push_back(maps.size());
        maps.push_back(std::move(a));type.push_back(kind);
    }
    stable_sort(order.begin(),order.end(),[&](int i,int j){return maps[i].F>maps[j].F;});
    vector<bool> placed(maps.size());
    for(int i:order) {
        Net& b=maps[i];
        if(placed[i]||type[i]==0)continue;
        for(int sign:{1,-1}){
            b.init(sign);
            for(int j:order){
                auto& a=maps[j];
                if(type[j]==2||placed[j]||a.F>=b.F||a.m>b.m||a.roots.size()>b.roots.size()||!b.covers(a))continue;
                Match attempt{a,b};
                if(attempt.propagate()>=0||!attempt.solve())continue;
                cout<<a.name<<" "<<b.name;
                for(int d:attempt.x)cout<<" "<<d;
                cout<<"\n";
                placed[j]=true;
            }
        }
    }
    return 0;
}
