// At a constant node at least one of its incident walls must be short.
// The constants below are rounded DOWN in units of 10^-6.
bool crowns(){
  constexpr int cut[11]={0,0,0,333333,577350,794654,0,0,577350,0,794654};
  bool seen[N]={};
  for(int i=0;i<nd;i++) if(!seen[i] && cut[K[i]]){
    int j=i; const int k=K[i];
    const Int h=(dy::Wide(unit)*cut[k])/1000000;
    for(;;){
      if(seen[j]){
        if(j==i)return false;
        break;
      }
      seen[j]=true;
      if(K[j]!=k||x[j].u>=h||O[j]<0)break;
      j=S[O[j]];
    }
  }
  return true;
}
// Each of two reflected triangles can be bisected from a 3 vertex
// to the midpoint of their common side. Both new crossings are right.
bool bevel(int start){
  for(int h=start;h<np;h++){
    int i=pairs_[h],j=O[i];
    if(T[id[i]].m==3 && T[id[j]].m==3 &&
       K[i]==K[S[i]] && K[i]==K[j] && K[j]==K[S[j]] &&
       K[S[S[i]]]==3 && K[S[S[j]]]==3)return true;
  }
  return false;
}
// Recompute the allowable corner relations for this prefix of the root order.
// Reachability of a short wall in at most m/2 steps is necessary at a C_m.
bool possible[M];
void restrict_menu(int root){
  for(int u=0;u<nt;u++){
    const auto &s=T[u].w;
    possible[u]=(prior[u]>=prior[root] || (Nfive!=12 && prior[u]==34)) && (Nfive<0 ||
       (fives[u]<=Nfive && cost[u]<=720-60*Nfive && (Nfive<=10||s.find('8')==string::npos)
        && (Nfive<=11||s.find(':')==string::npos)));
  }
  for(int k:{4,5,8,10}){
    Bits reach[16]={},next[16]={};
    auto h=(k==4||k==8?577350:794654);
    for(int z=0;z<16;z++)reach[z]=mask(I(Int(dy::Wide(unit)*h/1000000),unit));
    for(int i=0;i<k/2;i++){
      copy_n(reach,16,next);
      for(int u=0;u<nt;u++)if(possible[u]&&T[u].k[0]==k){
        auto &t=T[u]; next[grid(t.k[t.m-1])]|=across[u][t.m-1].apply(reach[grid(t.k[1])]);
      }
      copy_n(next,16,reach);
    }
    for(int u=0;u<nt;u++)if(possible[u]){
      auto &t=T[u];
      for(int i=0;i<t.m;i++)if(t.k[i]==k){
        int j=(i+t.m-1)%t.m;
        if(!(across[rot[u][i]][t.m-1].apply(reach[grid(t.k[(i+1)%t.m])]) & reach[grid(t.k[j])]))possible[u]=false;
      }
    }
  }
  if(!possible[root])return;
  for(int q:{36,45,60,72,90,120})for(int j=1;j<=nc;j++)for(int l=1;l<=nc;l++)corner[q][j][l]=Rel{};
  for(int u=0;u<nt;u++)if(possible[u]){
    auto&t=T[u];
    corner[t.q[0]][rank_[t.e[0]]][rank_[rev[t.e[t.m-1]]]].add(across[u][t.m-1]);
  }
  for(int a:{36,45,60,72,90,108,120,135,144,180,216,225,240,252,270,288}) {
    for(int j=1;j<=nc;j++)for(int l=1;l<=nc;l++)via[a][j][l]=Rel{};
    for(int q:{36,45,60,72,90,120})if(q<=a)
      for(int e=1;e<=nc;e++)for(int f=1;f<=nc;f++){
        auto &z=corner[q][e][f];
        for(int i=0;i<B;i++)if(z.b[i])for(int g=1;g<=nc;g++)
          via[a][e][g].b[i]|=via[a-q][f][g].apply(z.b[i]);
      }
  }
}

bool oddstar(){
  for(int i=0;i<nd;i++)if(K[i]==5){
    int j=i;
    while(T[id[j]].m==4 && K[S[j]]==4 && K[S[S[j]]]==3 && K[S[S[S[j]]]]==4 && O[j]>=0){
      j=S[O[j]]; if(j==i)return true; if(j<i)break;
    }
  }
  return false;
}
