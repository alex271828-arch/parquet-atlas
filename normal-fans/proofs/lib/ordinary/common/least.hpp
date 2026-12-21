int rankAt[M][5][2];
constexpr int canonMode=6;
void initRank(){
 for(int u=0;u<nt;u++){
  Face&t=T[u];
  for(int off=0;off<t.m;off++)for(int s=0;s<2;s++){
   int m=t.m,lead=(s?off+1:off)%m;
   int code=0;
   for(int j=0;j<5;j++)code=code*11+(j>=m?0:t.k[(lead+(s?-j:j)+m)%m]);
   int key=(canonMode&1?6-m:m);
   rankAt[u][off][s]=key*200000+(canonMode&2?-code:code);
  }
 }
}
int readNbr(int d,int dir){
 int v=O[d];return v<0?-1:rankAt[id[v]][v-face0[v]][dir];
}
bool keepRoot(){
 int pivot[3]={1,0,2};
 if(canonMode&4)swap(pivot[0],pivot[1]);
 for(int h=0;h<nd;h+=T[id[h]].m)if(T[id[h]].m==3){
  int f=h;while(K[f]!=K[0]&&f<h+2)++f;
  if(K[f]!=K[0])continue;
  for(int dir=(h==0);dir<2;dir++){
   if(K[h+(f-h+1+dir)%3]!=K[1] || K[h+(f-h+2-dir)%3]!=K[2])continue;
   int edge[3];
   for(int k=0;k<3;k++)
    edge[k]=h+(f-h+(dir?2-pivot[k]:pivot[k]))%3;
   bool decisive=false;
   auto test=[&](int d,int q){
    int a=readNbr(d,0),b=readNbr(q,dir);
    if(a<0||b<0||a<b)decisive=true;
    return a>=0&&b>=0&&b<a;
   };
   for(int k=0;k<3&&!decisive;k++)if(test(pivot[k],edge[k]))return false;
   for(int k=0;k<3&&!decisive;k++){
    int a=O[pivot[k]],b=O[edge[k]],m=T[id[a]].m;
    for(int j=1;j<m&&!decisive;j++)
     if(test(face0[a]+(a-face0[a]+j)%m,face0[b]+(b-face0[b]+(dir?-j:j)+m)%m))return false;
   }
  }
 }
 return true;
}
