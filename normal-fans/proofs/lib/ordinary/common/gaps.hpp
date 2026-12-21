#ifdef FAST
#include "fast.hpp"
constexpr int lim=32;
#else
constexpr int lim=80;
#endif
// Coarsen each cosine to one of 64 cells. Tests on cells must be inclusive.
// Every one-sided implication follows from solving the polar link with
// dyadic intervals covering the conditioning cell.
#include <bit>
using Bits=uint64_t;
constexpr int B=64;
constexpr Int step=2*unit/B;
int cell(Int a){return min(B-1,int((a+unit)/step));}
I wall(int i){return {step*i-unit,step*(i+1)-unit};}
int low(Bits m){return countr_zero(m);}
int high(Bits m){return B-1-countl_zero(m);}
Bits mask(I x){return x.ok()? (~Bits(0)<<cell(x.l)) & (~Bits(0)>>(B-1-cell(x.u))):0;}
I hull(Bits m){return m ? I(wall(low(m)).l,wall(high(m)).u) : I(1,0);}
template<class Func> void each(Bits m,Func f) { while(m){f(low(m));m&=m-1;} }
struct Rel {
  Bits b[B]={};
  Bits apply(Bits m) const {
    Bits y=0;
    each(m,[&](int i){y|=b[i];});
    return y;
  }
  void add(const Rel &r) { for(int i=0;i<B;i++) b[i]|=r.b[i]; }
};
constexpr int U=36;
Rel via[361][U][U], corner[123][U][U];
int rank_[256], nc;
Rel across[M][5];
int rot[M][5];
bool can(int a,int e,I x,int f,I y) {
  if(a==0) return e==f&&overlaps(x,y);
  if(!gap[a][e][f]) return false;
  return via[a][rank_[e]][rank_[f]].apply(mask(x))&mask(y);
}
void tables() {
  for(int u=0;u<nt;u++) {
    auto &t=T[u];
    if(!rank_[t.e[0]]) rank_[t.e[0]]=++nc;
    for(int j=0;j<t.m;j++){
      string v=t.w.substr(j)+t.w.substr(0,j);
      int k=0;
      while(k<nt&&T[k].w!=v) k++;
      assert(k<nt);
      rot[u][j]=k;
    }
  }
  assert(nc<U);
  for(int u=0;u<nt;u++) {
    auto &t=T[u];
    for(int i=0;i<B;i++) {
      I q[5];
      copy_n(t.init,t.m,q);
      if(!merge(q[0],wall(i))) continue;
      if(t.m==5){
        for(int k=0;k<B;k++) {
          I z[5];
          copy_n(q,5,z);
          if(!merge(z[1],wall(k))||!solve(t,z))continue;
          for(int j=0;j<5;j++) across[u][j].b[i]|=mask(z[j]);
        }
      } else if(solve(t,q))for(int j=0;j<t.m;j++) across[u][j].b[i]=mask(q[j]);
    }
    corner[t.q[0]][rank_[t.e[0]]][rank_[rev[t.e[t.m-1]]]].add(across[u][t.m-1]);
  }
  for(int u=0;u<nt;u++) {
    auto &t=T[u];
    for(int j=0;j<t.m;j++) {
      I &z=t.init[j];
      assert(merge(z,hull(across[rot[u][j]][0].apply(mask(z)))));
    }
  }
  // Compute possible endpoint cells by adding one sector at a time.
  for(int e=1;e<=nc;e++) for(int i=0;i<B;i++) via[0][e][e].b[i]=Bits(1)<<i;
  for(int a=1;a<=360;a++) for(int q:{36,45,60,72,90,120}) if(q<=a)
    for(int e=1;e<=nc;e++) for(int f=1;f<=nc;f++) {
      auto &z=corner[q][e][f];
      for(int i=0;i<B;i++) if(z.b[i]) for(int g=1;g<=nc;g++)
        via[a][e][g].b[i]|=via[a-q][f][g].apply(z.b[i]);
    }
}
// Only recheck chambers affected by the last attachments or contractions.
// Every return value of true simply means no contradiction was proved.
#ifdef HYBRID
extern string trail; int switchAt;
#endif
bool contract(int start) {
#ifdef HYBRID
  bool useShort=trail.size()>size_t(switchAt);
  const int lim=useShort?32:80;
  const Int slop=useShort?unit/20000:unit/1000000;
#endif
  bool active[N]={};
  int queue[N], head=0,tail=0;
  auto push=[&](int i) {
    if(!active[i]) {queue[tail++%N]=i; active[i]=true;}
  };
  auto send=[&](int i,int j){
    I p=x[j];
    if(!merge(x[j],x[i]))return false;
    if(x[j].l-p.l>slop||p.u-x[j].u>slop) push(face0[j]);
    return true;
  };
  for(int h=start;h<np;h++) {
    int i=pairs_[h],j=O[i];
    if(!send(i,j)||!send(j,i)) return false;
  }
  while(head<tail&&head<lim) {
    int d=queue[head++%N];
    active[d]=false;
    int u=id[d];
    auto &t=T[u];
    if(t.m<=3)continue;
    I *v=x+d;
    int narrowCount=0;
    for(int j=0;j<t.m;j++) {
      narrowCount+=v[j].u-v[j].l<unit/10000;
      Bits b=mask(v[j]);
      if(b==mask(t.init[j]) && popcount(b)>2)continue;
      int h=rot[u][j];
      for(int k=0;k<t.m;k++)if(!merge(v[(j+k)%t.m],hull(across[h][k].apply(b)))) return false;
    }
#ifdef HYBRID
    if(!(useShort?reduceLink(t,v):solve(t,v)))return false;
#elif defined(FAST)
    if(!reduceLink(t,v))return false;
#else
    if(!solve(t,v))return false;
#endif
    for(int j=d;j<d+t.m;j++) if(O[j]>=0&&!send(j,O[j]))return false;
  }
  return true;
}
