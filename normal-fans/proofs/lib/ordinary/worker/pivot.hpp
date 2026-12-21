// Leave ordinary triangle rooting intact through the 466 case. If all
// triangles are 566, start on a chamber of positive area excess.
#include "excess.hpp"
namespace pivot {
void setup(){
  const vector<string> roots = {ROOT_READINGS};
  for(int u=0;u<nt;u++){
    const auto &t=T[u];
    if(t.m==3){
      // Earlier triangles have priorities 1..4. Keep 566 admissible after
      // every excess root, and also after every earlier triangle.
      if(prior[u]!=5)continue;
      prior[u]=10000000;
    }
    // When only 566 triangles remain, 3438 and 343(10) have their own earlier roots.
    // These words are retained in all triangle-rooted cases.
    if(t.w.find_first_of("8:")!=string::npos){prior[u]=5;continue;}
    for(int i=0;i<t.m;i++)for(int b=0;b<2;b++){
      string v=t.w;
      int code=0;
      for(int j=0;j<5;j++){
        if(j<t.m)v[j]=t.w[(i+(b?-j:j)+t.m)%t.m];
        code=code*10+(j<t.m?v[j]-'0':0);
      }
      label[u][i][b]=t.m*100000-code;
      auto it=find(roots.begin(),roots.end(),v);
      if(it!=roots.end())prior[u]=6+int(it-roots.begin());
    }
    assert((prior[u]<10000000)==(cost[u]>0 && cost[u]<=720-12*goal));
  }
}
bool keep(int left,int five){
  if(T[id[0]].m==3)return keepRoot();
  // In these roots the only possible triangle is a 566. Keep at least
  // 12 units and one 5 available until the first such triangle appears.
  if(left<12 || five>=goal){
    bool triangle=false;
    for(int d=0;d<nd;d+=T[id[d]].m)if(T[id[d]].m==3){
      assert(prior[id[d]]==10000000);
      triangle=true;
      break;
    }
    if(!triangle)return false;
  }
  return excess::least();
}
}
