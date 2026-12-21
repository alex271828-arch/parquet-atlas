// Extra area, rooting and necessary equilibrium constraints on partial maps.
int goal,Nfive;
int fives[M], cost[M], prior[M], label[M][5][2];
long long balanceBad=0, canonBad=0;

void setup(){
  for(int u=0;u<nt;u++){
    const auto &t=T[u];
    fives[u]=count(t.w.begin(),t.w.end(),'5');
    cost[u]=t.A-12*fives[u];
    cin >> prior[u]; assert(cin);
    for(int i=0;i<t.m;i++) for(int b=0;b<2;b++){
      int code=0;
      for(int j=0;j<5;j++)code=11*code+(j<t.m?t.k[(i+(b?-j:j)+t.m)%t.m]:0);
      label[u][i][b]=t.m*200000-code;
    }
  }
}
#include "least.hpp"
bool least(){
  for(int i=0;i<nd;i+=T[id[i]].m)if(prior[id[i]]==prior[id[0]]){
    int m=T[id[i]].m;
    for(int k=0;k<m;k++)for(int b=0;b<2;b++){
      if(i==0&&k==0&&!b)continue;
      if(label[id[i]][k][b]!=label[id[0]][0][0])continue;
      for(int t=0;t<m;t++){
        int d=O[t],e=O[i+(k+(b?m-1-t:t))%m];
        if(d<0||e<0)break;
        int l=label[id[d]][d-face0[d]][0];
        int r=label[id[e]][(e-face0[e]+b)%T[id[e]].m][b];
        if(r<l)return false;
        if(r>l)break;
      }
    }
  }
  return true;
}
// The core is tested only at closure. New chambers can create one.
bool stalled(){
  int deg[N]={}, q[N], head=0, tail=0, count=0;
  for(int j=0;j<nd;j+=T[id[j]].m){
    count++;
    deg[j]=T[id[j]].m;
    if(deg[j]<=3)q[tail++]=j;
  }
  while(head<tail){
    int d=q[head++];
    for(int j=d;j<d+T[id[d]].m;j++){
      int other=face0[O[j]];
      if(--deg[other]==3)q[tail++]=other;
    }
  }
  return tail<count;
}

namespace weights{
int a[N];
int findeq(int i){while(a[i]!=i){a[i]=a[a[i]];i=a[i];}return i;}
bool join(int i,int j){i=findeq(i);j=findeq(j);if(i==j)return false;a[i]=j;return true;}
struct Ring{int e[10];};
struct Sum{int u,v,w;};
#include "optional.hpp"
bool check(){
  bool seen[N]={};
  Ring poles[12],six[N/6+1]; Sum sums[N];
  int np=0,ns=0,nt=0;
  for(int i=0;i<nd;i++)a[i]=O[i]<0?i:min(i,O[i]);
  for(int i=0;i<nd;i++)if(!seen[i]){
    int j=i,h=0;Ring r;
    do{
      assert(h<10);seen[j]=true;r.e[h++]=j;
      if(O[j]<0){j=-1;break;}
      j=S[O[j]];
    }while(!seen[j]);
    if(j!=i)continue;
    if(h>=8)continue; // No partial implications for order 8 or 10.
    bool equal=h==3;
#ifndef TRIANGLES
    // Every other node has a rational compass in this branch.
    equal|=COUNT==1&&K[i]==5;
#endif
    if(equal){
      for(int k=1;k<h;k++)join(i,r.e[k]);
    }else if(h==4){
      int p=0;
      while(p<4 && !(K[r.e[(p+1)%4]]==6&&K[r.e[(p+2)%4]]==6))p++;
      join(r.e[p%4],r.e[(p+2)%4]);
      if(p==4)join(r.e[1],r.e[3]);
      else sums[nt++]={r.e[(p+3)%4],r.e[(p+1)%4],r.e[p]};
    }else if(h==5&&K[i]==5) poles[np++]=r;
    else if(h==5){
      int p=0;while(K[r.e[p]]!=3)p++;
      sums[nt++]={r.e[p],r.e[(p+2)%5],r.e[(p+3)%5]};
      sums[nt++]={r.e[(p+4)%5],r.e[(p+1)%5],r.e[(p+2)%5]};
    }else{assert(h==6);six[ns++]=r;}
  }
  bool change=true;
  while(change){
    change=false;
    for(int i=0;i<np;i++){
      int *e=poles[i].e;
      for(int j=0;j<5;j++){
        int u=e[(j+1)%5],v=e[(j+4)%5],w=e[(j+2)%5],t=e[(j+3)%5];
        if(findeq(u)==findeq(v))change|=join(w,t);
        else if(findeq(w)==findeq(t))change|=join(u,v);
      }
    }
    for(int i=0;i<ns;i++){
      int *e=six[i].e;
      for(int j=0;j<3;j++)if(findeq(e[j])==findeq(e[j+3])){
         for(int k=0;k<3;k++)change|=join(e[k],e[k+3]);break;
      }
    }
  }
  for(int i=0;i<nt;i++){
    auto [u,v,w]=sums[i];
    if(contradiction(u,v,w))return false;
  }
  return true;
}
}
