// Disk recursion adapted from pp-reverse/extra/d.cpp, with polar intervals.
#include "settings.hpp"
#ifdef NDEBUG
#error Assertions required
#endif
#include <cstdint>
#include <bit>
#include "trans.hpp"
#include "gaps.hpp"
#include "jobs.hpp"
#include "exact.hpp"
#include "bound.hpp"
#include "split.hpp"
#include "local.hpp"
#include "completion.hpp"

bool markedBelt=false;
int legtag=0;
bool invalid(int a, int b) { return !tag_ok(tags[a],tags[b]) || !overlaps(x[a], x[b]); }
void pairup(int a, int b) {
  assert(a != b && O[a] < 0 && O[b] < 0);
  pairs_[np++] = a;
  O[a] = b;
  O[b] = a;
}
void undo(int d, int p) {
  while (np > p) {
    int x = pairs_[--np];
    O[O[x]] = -1;
    O[x] = -1;
  }
  nd = d;
}
Hole tile(int id) {
  auto &t = T[id];
  assert(nd + t.m <= N);
  Hole v;
  int z = nd;
  for (int j = 0; j < t.m; j++) {

    tags[nd] = t.m==3 ? match[id][0][j] : 0;
    x[nd] = t.init[j];
    K[nd] = t.k[j];
    ::id[nd] = id;
    face0[nd] = z;
    E[nd] = t.e[j];
    O[nd] = -1;
    S[nd] = z + (j + 1) % t.m;
    v.push_back({nd++, 360 / t.k[j]});
  }
  if(markedBelt && t.m==4 && count(t.w.begin(),t.w.end(),'4')==2)
    for(int j=0;j<4;j++)
      if((t.k[j]==5&&t.k[(j+1)%4]==3)||(t.k[j]==3&&t.k[(j+1)%4]==5))
        tags[z+j]=legtag;
  return v;
}
int area(const Hole &h) {
  int a = 360;
  for (auto i : h)
    a += 180 - i.q;
  return a;
}
// Close every zero gap and check all remaining corner deficits.
bool clean(Hole &b) {
  while (!b.empty()) {
    int m = b.size();
    if (m < 2)
      return false;
    int i = 0;
    while (i < m && b[i].q < 360)
      i++;
    if (i == m)
      break;
    int j = (i + m - 1) % m;
    if (b[i].q > 360 || E[b[j].i] != rev[E[b[i].i]])
      return false;
    if (invalid(b[j].i, b[i].i))
      return false;
    if (m == 2 && b[j].q != 360)
      return false;
    pairup(b[j].i, b[i].i);
    if (m == 2) {
      b.clear();
      return true;
    }
    b[(i + 1) % m].q += b[j].q;
    if (i > 0)
      b.erase(b.begin() + j, b.begin() + i + 1);
    else {
      b.pop_back();
      b.erase(b.begin());
    }
  }
  int m = b.size();
  if (m == 0)
    return true;
  if (m < 3 || area(b) < mod)
    return false;
  for (int i = 0, j = m - 1; i < m; j = i++)
    if (!gap[360 - b[i].q][E[b[i].i]][rev[E[b[j].i]]])
      return false;
  return true;
}
void show() {
  ++out;
  cout << "!" << nd;
  for (int i = 0; i < nd; i++) {
    assert(O[i] >= 0);
    cout << ' ' << K[i] << ' ' << S[O[i]] << ' ' << O[i];
  }
  cout << " ; ";
}
void grow(Patch &P, int left) {
  if((T[id[0]].m==3||markedBelt) && Nfive>=2 && forcedSplit())return;
  if(!visit())return;
  ++calls;
  int five=0, pents=0,n4=0,parity=0;
  for(int d=0;d<nd;d+=T[id[d]].m){n4+=completion::quad[id[d]];parity^=completion::par[id[d]];five+=fives[id[d]];pents+=T[id[d]].m==5;}
  bool unc=Nfive<0; int budget=unc?9999:left-12*(goal-five);
  if ((!unc&&five>goal)||budget<0||(!pents&&left<12))return;
  completion::Need need(left,goal-five,n4,parity,pents);
  if(!unc&&!need.test())return;
#ifdef TRIANGLES
  int eights=0,tens=0;
  for(int i=0;i<nd;i++){
    eights+=K[i]==8;
    tens+=K[i]==10;
  }
  if(budget<15*((8-eights%8)%8)+6*((10-tens%10)%10))return;
  bool keep=T[id[0]].m==3?keepRoot():least();
#elif COUNT == 12 || COUNT == 0
  bool keep=firstPent();
#else
  bool keep=star();
#endif
  if(!keep){canonBad++;return;}
#ifndef NOBAL
  if (!unc&&!weights::check()){balanceBad++;return;}
#endif
  if (P.empty()) {
    assert(unc||five==goal);
    assert(left == 0);
    assert(pents);
#ifdef STALLED
    if(!stalled())return;
#endif
    show();
    return;
  }
  int a = 0;
  for (int j = 1; j < P.size(); j++)
    if (P[j].size() < P[a].size())
      a = j;
  Hole b = P[a];
  int m = b.size(), A = area(b);
  assert(A <= left);
  int score = 10000000, z = -1;
  vector<int> ids;
  for (int i = 0; i < m; i++) {
    int r = (i + 1) % m, j = (i + m - 1) % m;
    if(!can(360-b[i].q,E[b[i].i],x[b[i].i],rev[E[b[j].i]],x[b[j].i]))return;
    vector<int> ls;
    for (int id : use[rev[E[b[i].i]]]) {
      auto &t = T[id];
      if((!unc&&fives[id]+five>goal)||cost[id]>budget) continue;
      if(!possible[id]) continue;
      if (t.A > A || !overlaps(t.init[0], x[b[i].i]))
        continue;
      int u = 360 - b[i].q - 360 / t.k[1], v = 360 - b[r].q - 360 / t.k[0];
      if (u < 0 || v < 0)
        continue;
      if (!gap[u][t.e[1]][rev[E[b[j].i]]] ||
          !gap[v][E[b[r].i]][rev[t.e[t.m - 1]]])
        continue;
      if(!unc&&!need.test(id))continue;
      Bits g=mask(x[b[i].i]);
      if(!can(u,t.e[1],hull(across[id][1].apply(g)),rev[E[b[j].i]],x[b[j].i]) ||
          !can(v,E[b[r].i],x[b[r].i],rev[t.e[t.m-1]],hull(across[id][t.m-1].apply(g)))) continue;
      ls.push_back(id);
    }
    int sc = int(ls.size()) * 1000 - b[i].q - b[r].q;
#ifdef TRIANGLES
    int d=b[i].i;
    sc+=int(1500.0*(x[d].u-x[d].l)/unit);
    if(tags[d])sc-=1200;
    if(ls.empty())sc-=1000000;
#elif COUNT > 0 && COUNT < 12
    if(K[b[i].i]==5||K[S[b[i].i]]==5)sc-=100000;
#endif
    if(T[id[0]].w=="3454" && Nfive<10 && (K[d]==5||K[S[d]]==5))sc+=5000;
    if (sc < score) {
      score = sc;
      z = i;
      ids.swap(ls);
    }
  }
  assert(z >= 0);
  rotate(b.begin(), b.begin() + z, b.end());
  int d = b[0].i, h = nd, p = np;

#ifdef TRIANGLES
  int previous[N];
  copy_n(tags,h,previous);
#endif
  Patch rest = P;
  rest.erase(rest.begin() + a);
  for (int id : ids) {
    Choice rec(id+1); if(!rec.ok)continue;
    tried++;
    auto &t = T[id];
    Hole y = tile(id);
    if (invalid(d, y[0].i)) {
      undo(h, p);
      continue;
    }
    pairup(d, y[0].i);
    int q = y[0].q;
    y.erase(y.begin());
    y[0].q += b[0].q;
    y.insert(y.end(), b.begin() + 1, b.end());
    y[t.m - 1].q += q;
    if (clean(y)) {
      if (!y.empty())
        rest.push_back(y);
      I orig[N];
      copy_n(::x, h, orig);
      if (!bevel(p) && infer(p) && contract(p) && crowns() && !oddstar())
        grow(rest, left - t.A);
      else
        metric++;
      copy_n(orig, h, ::x);
#ifdef TRIANGLES
      copy_n(previous,h,tags);
#endif
      if (!y.empty())
        rest.pop_back();
    }
    undo(h, p);
  }
  // Otherwise zip to a nonconsecutive exposed edge, leaving two disks.
  for (int j = 3; j + 2 < m; j++)
    if (E[d] == rev[E[b[j].i]]) {
      Choice rec(2048+j); if(!rec.ok)continue;
      if (invalid(d, b[j].i))
        continue;
      split++;
      Hole x(b.begin() + 1, b.begin() + j), y(b.begin() + j + 1, b.end());
      x.front().q += b[j].q;
      y.front().q += b[0].q;
      pairup(d, b[j].i);
      if (clean(x) && clean(y)) {
        if (!x.empty())
          rest.push_back(x);
        if (!y.empty())
          rest.push_back(y);
        I orig[N];
        copy_n(::x, h, orig);
        if (!bevel(p) && infer(p) && contract(p) && crowns() && !oddstar())
          grow(rest, left);
        else
          metric++;
        copy_n(orig, h, ::x);
#ifdef TRIANGLES
      copy_n(previous,h,tags);
#endif
        if (!x.empty())
          rest.pop_back();
        if (!y.empty())
          rest.pop_back();
      }
      undo(h, p);
    }
}

#include "belt.hpp"
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  cin>>Nfive;goal=Nfive*5; init();
  tables();
  read_exact();
  setup();
#ifdef TRIANGLES
  initRank();
  assert(nTags>=0);
#else
  assert(nTags==0);
#endif
#ifdef FAST
  boxes::mode=19; boxes::build();
#endif
  completion::initialize();
  for(int i=0;i<nt;i++)if(T[i].w=="566")legtag=match[i][0][0];
  assert(legtag>0);
  string root,task;
  int last_u=-1,last_n=-2; while(cin>>Nfive>>root>>task>>quota) { goal=5*Nfive;
    assert(task[0]=='x');
    input=task.substr(1);
    calls=out=tried=metric=split=visits=parts=balanceBad=canonBad=0;
    nd=np=0;
    int u=0;while (u<nt && T[u].w!=root) ++u;
    assert(u<nt && prior[u]<10000000);
    if(last_n!=Nfive||last_u!=u){restrict_menu(u);last_n=Nfive;last_u=u;}
    if(!possible[u]){
      cout<<"= 1 0 0 0 0 0 0 0"<<endl;
      continue;
    }
    if(root=="3445"){
      assert(Nfive==12);
      // 44 sides form an equator. A common angular length 2 pi / m
      // is enclosed in a closed dyadic interval by the generator.
      if(input.empty())++visits;
      for(auto [m,low,high]:belt){
        Choice rec(m); if(!rec.ok)continue;
        markedBelt=m==10;
        nd=np=0;
        Patch P{tile(u)};
        assert(narrow(0,5));
        if(merge(x[1],I(low,high)) && solve(T[u],x)) grow(P,720-T[u].A);
        markedBelt=false;
      }
      if(!visits && input.empty())visits=1;
    }else{
      Patch P{tile(u)};
      assert(narrow(0,5));
      grow(P,720-T[u].A);
    }
    assert(visits>0);
    cout<<"= "<<visits<<" "<<tried<<" "<<out<<" "<<metric<<" "<<balanceBad<<" "<<canonBad<<" "<<split<<" "<<parts<<endl;
  }
}
