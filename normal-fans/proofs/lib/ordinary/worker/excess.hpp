// For 3 through 11 poles choose a face of positive area excess.
// The generated list specifies one reading of each possible root word.
namespace excess {
void setup(){
  const vector<string> roots = {ROOT_READINGS};
  for(int u=0;u<nt;u++){
    prior[u]=10000000;
    const auto &t=T[u];
    if(cost[u]==0 || cost[u]>720-12*goal)continue;
    for(int i=0;i<t.m;i++)for(int b=0;b<2;b++){
      string v=t.w;
      for(int j=0;j<t.m;j++)v[j]=t.w[(i+(b?-j:j)+t.m)%t.m];
      auto it=find(roots.begin(),roots.end(),v);
      if(it!=roots.end())prior[u]=int(it-roots.begin())+1;
    }
    assert(prior[u]<10000000);
  }
}
// Compare the neighbours across all sides of the chosen face.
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
}
