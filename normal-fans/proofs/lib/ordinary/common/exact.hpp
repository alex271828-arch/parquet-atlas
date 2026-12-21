// Positive labels identify a pool of algebraic cosines. Zero means unknown.
// The table answers validity and propagates any further recognized values.
using Result = array<int,5>;
vector<Result> match[M];
int tags[N], nTags;
void read_exact() {
  if(!(cin>>nTags)){nTags=0;return;}
  for(int u=0;u<nt;u++) {
    int m=T[u].m;
    int size=m==3 ? 1 : m==4 ? nTags : 2*nTags*nTags;
    match[u].resize(size);
    for(auto &row:match[u]) for(int j=0;j<m;j++)cin>>row[j];
    assert(cin);
    if(m==3) assert(match[u][0][0]>0);
  }
}
bool tag_ok(int a,int b) {return !a||!b||a==b;}
bool infer(int start) {
  if(!nTags)return true;
  int queue[N*2], head=0,tail=0;
  auto join=[&](int d,int v){
    if(tags[d])return tag_ok(tags[d],v);
    if(v){tags[d]=v;queue[tail++]=d;}
    return true;
  };
  for(int h=start;h<np;h++) {
    int i=pairs_[h],j=O[i];
    if(!join(i,tags[j])||!join(j,tags[i]))return false;
  }
  while(head<tail) {
    int d=queue[head++],h=face0[d],a=id[d],m=T[a].m;
    if(O[d]>=0&&!join(O[d],tags[d]))return false;
    if(m==3)continue;
    auto apply=[&](int i,int index) {
      auto &r=match[rot[a][i]][index];
      if(r[0]<0)return false;
      for(int j=0;j<m;j++)if(!join(h+(i+j)%m,r[j]))return false;
      return true;
    };
    if(m==4) {
      if(!apply(d-h,tags[d]-1))return false;
    } else for(int i=0;i<m;i++)if(tags[h+i])for(int offset:{-1,2}){
      int k=h+(i+offset+m)%m;
      if(tags[k]&&(d==h+i||d==k)){
        int index=((offset==2)*nTags+tags[h+i]-1)*nTags+tags[k]-1;
        if(!apply(i,index))return false;
      }
    }
  }
  return true;
}
