// Anchorless B pilot. Sector at d lies between prev[d] and d.
// Face successor is next[twin[d]]. All angles use units of 30 degrees.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
constexpr int max_words = 128, N=120;
#include "bounds.hpp"
using narrow::I;
using narrow::one;
struct Pattern {string w; int cost,order; I cone[5];};
vector<Pattern> stars;
void generate(string s="",int weight=0) {
 if(weight>=12)return;
 if(s.size()>=3) {
  int n=s.size(),i=stars.size();
  assert(i<max_words);
  narrow::chars[i]=s.substr(1)+s[0];
  Pattern p{s,12-weight,n};
  fill_n(p.cone,n,one);
  if(narrow::bounded(i,n,p.cone))stars.push_back(p);
  else throw runtime_error("infeasible initial star");
 }
 if(s.size()<5)for(int a=2;a<=4;a++) generate(s+"  346"[a], weight+a);
}
int first[24], owner[N], nxt[N], prv[N], sector[N], word[N];
struct State {
 int used=0,v=0,r=24,balance=0;
 int8_t mate[N];
 I iv[N];
 int add(int w) {
  auto &p=stars[w];
  int d=used;
  first[v]=d;r-=p.cost;balance+=4-p.order;
  for(int i=0;i<p.order;i++) {
   word[used]=w;owner[used]=v;
   sector[used]=p.w[i]-'0';prv[used]=d+(i+p.order-1)%p.order;nxt[used]=d+(i+1)%p.order;
   iv[used]=p.cone[i];mate[used++]=-1;
  }
  ++v;return d;
 }
 bool connect(int a,int b) {
  assert(mate[a]<0&&mate[b]<0);
  mate[a]=b;mate[b]=a;
  I x=iv[a]=iv[b]=narrow::cap(iv[a],iv[b]);
  if(!x.ok())return false;
  unsigned dirty=(1<<owner[a])|(1<<owner[b]);
  for(int round=0;dirty&&round<12;++round) {
   unsigned q=dirty;dirty=0;
   while(q) {
    int i=__builtin_ctz(q);q&=q-1;
    int d=first[i],w=word[d],n=stars[w].order;
    if(!narrow::bounded(w,n,iv+d))return false;
    for(int j=d;j<d+n;j++)if(mate[j]>=0){
     int t=mate[j];I &y=iv[t];
     if(y.l!=iv[j].l||y.u!=iv[j].u)dirty|=1<<owner[t];
     y=iv[j];
    }
   }
  }
  return true;
 }
};
int turn(int s){return 12/s;} // sum 12 per face
uint64_t nodes=0,leaves=0,roots=0,cap=0;
void search(State s) {
 if(cap&&nodes>=cap)return;
 ++nodes;
 int open[N],k=0,pid[N],path[N],h[N],m=0;
 unsigned adj[24]={}, seen[24]={};
 for(int d=0;d<s.used;d++){
  int b=s.mate[d];
  if(b<0)open[k++]=d;
  else{
   unsigned &x=adj[owner[d]],bit=1<<owner[b];
   if(owner[b]==owner[d]||(x&bit))return;
   x|=bit;
  }
 }
 again:
 fill_n(pid,s.used,-1);m=0;
 for(int pass=0;pass<2;pass++)for(int a=0;a<s.used;a++){
  if(pid[a]>=0||(!pass&&s.mate[prv[a]]>=0))continue;
  bool tri=true;int d=a,sum=0;unsigned mask=0;
  do {
   unsigned bit=1<<owner[d];
   if(mask&bit||(sector[d]==4)!=(sector[a]==4))return;
   mask|=bit;sum+=turn(sector[d]);if(sum>12)return;
   tri&=stars[word[d]].order==3;
   pid[d]=m;
   int b=s.mate[d];
   if(b<0) {
    if(sum==12) {
     int c=prv[a];
     if(owner[c]==owner[d]||(adj[owner[d]]&(1<<owner[c]))||tri||!s.connect(c,d))return;
     adj[owner[c]]|=1<<owner[d];adj[owner[d]]|=1<<owner[c];
     k=0;for(int i=0;i<s.used;i++)if(s.mate[i]<0)open[k++]=i;
     goto again;
    }
    break;
   }
   d=nxt[b];
  }while(d!=a);
  if(d==a&&s.mate[d]>=0&&(sum!=12||tri))return;
  path[m]=sum;h[m++]=a;
 }
 // Convexity forbids nonconsecutive vertices on a face being neighbors.
 for(int j=0;j<m;j++){
  int a=h[j],d=a;if(s.mate[prv[d]]<0)continue;
  unsigned mask=0;
  do{mask|=1<<owner[d];d=nxt[s.mate[d]];}while(d!=a);
  do{
   unsigned x=adj[owner[d]]&mask;
   if(__builtin_popcount(x)!=2||((seen[owner[d]]&mask)&~x))return;
   seen[owner[d]]|=mask^(1<<owner[d]);d=nxt[s.mate[d]];
  }while(d!=a);
 }
 if(k==0){
  if(s.r||s.v-s.used/2+m!=2)return;
  ++leaves;
  for(int i=0;i<s.used;i++) cout<<sector[i]<<','<<nxt[s.mate[i]]<<','<<int(s.mate[i])<<' ';
  cout<<'\n';return;
 }
 int hole[N],budget[N],holes=0;
 fill_n(hole,s.used,-1);
 for(int i=0;i<k;i++) {
  int a=open[i];if(hole[a]>=0)continue;
  int c=12,d=a,n=0;unsigned mask=0;
  do{
   hole[d]=holes;c+=6;++n;mask|=1<<owner[d];
   d=nxt[d];
   while(true){
    c-=turn(sector[d]);
    if(s.mate[d]<0)break;
    d=nxt[s.mate[d]];
   }
  }while(d!=a);
  if(c<0||(!c&&n%2)||(c&&__builtin_popcount(mask)<3))return;
  budget[holes++]=c;
 }
 if(s.v-(s.used-k)/2+m-k+holes!=2)return;
 int pick=-1,fewest=N+max_words+1;int opts[N+max_words];
 for(int i=0;i<k;i++){
  int a=open[i],l=pid[a],r=pid[nxt[a]],p=sector[a],q=sector[nxt[a]];
  if(l==r)return;
  int temp[N+max_words],n=0;
  for(int j=0;j<k;j++){
   int b=open[j];
   if(hole[a]!=hole[b]||owner[a]==owner[b]||(adj[owner[a]]&(1<<owner[b])))continue;
   if(!narrow::cap(s.iv[a],s.iv[b]).ok())continue;
   int u=pid[b],v=pid[nxt[b]];
   if((p==4)!=(sector[nxt[b]]==4)||(q==4)!=(sector[b]==4))continue;
   if(l==v||r==u||path[l]+path[v]>12||path[r]+path[u]>12)continue;
   temp[n++]=-1-b;
  }
  if(n>=fewest)continue;
  if(budget[hole[a]])for(int w=0;w<int(stars.size());w++){
   auto &t=stars[w];if(t.cost>budget[hole[a]]||s.balance+4-t.order>4+s.r-t.cost)continue;
   int u=t.w[0]-'0',v=t.w[1]-'0';
   if((p==4)!=(v==4)||(q==4)!=(u==4))continue;
   if(path[l]+turn(v)>12||path[r]+turn(u)>12)continue;
   if(!narrow::cap(s.iv[a],t.cone[0]).ok())continue;
   temp[n++]=w;
   if(n>=fewest)break;
  }
  if(!n)return;
  if(n<fewest){pick=a;fewest=n;copy_n(temp,n,opts);}
 }
 for(int j=0;j<fewest;j++){
  State t=s;
  int b=opts[j];b=b<0?-1-b:t.add(b);
  if(t.connect(pick,b))search(t);
 }
}
void seed(State s){
 if(cap&&nodes>=cap)return;
 if(s.v==5){
  if(!s.connect(first[4],prv[0]))return;
  roots++;search(s);return;
 }
 for(int w=0;w<int(stars.size());w++){
  auto &t=stars[w];
  if(t.w[0]!=(s.v?'6':'3')||t.cost>s.r)continue;
  State x=s;int d=x.add(w);
  if(!s.v||x.connect(first[s.v-1],prv[d]))seed(x);
 }
}
int main(int argc,char**argv){
 cap=argc>1?stoull(argv[1]):0;narrow::setup();generate();seed(State{});
 cerr<<"roots "<<roots<<" nodes "<<nodes<<" leaves "<<leaves<<" cap "<<cap<<"\n";
}
