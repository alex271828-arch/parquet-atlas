extern int rot[M][5];
// Cover the feasible set of each pentagonal shape by interval boxes.
// Query interval hulls over coordinate quadrants. Only exclusion is used.
namespace boxes {
constexpr int B=96;
constexpr int middle=2*B;
int chart[M],offset[M],cnt=0;
struct Box{
 float L[5],U[5];
 void reset(){for(int j=0;j<5;j++)L[j]=1048576,U[j]=-1048576;}
 void add(const Box& a){
  for(int j=0;j<5;j++)L[j]=min(L[j],a.L[j]),U[j]=max(U[j],a.U[j]);
 }
};
struct Table{
 Box tab[B][B];
 int i,j,si,sj;
 void init(int a,int b,int c,int d){
   i=a;j=b;si=c;sj=d;for(auto&r:tab)for(auto&v:r)v.reset();
 }
 void accumulate(){
  for(int a=B-1;a>=0;a--)for(int b=B-1;b>=0;b--){
    if(a+1<B)tab[a][b].add(tab[a+1][b]);
    if(b+1<B)tab[a][b].add(tab[a][b+1]);
  }
 }
};
Table data[3][40];
inline int bin(Int u){return int(min<Int>(B-1,((u+unit)*B)/(2*unit)));}
int mode=0;
long long leaves=0;
void cover(Face&t,Table *tables,I*v,int dep,int maxdep){
 if(!solve(t,v))return;
 int j=0;
 for(int k=1;k<5;k++)if(v[k].u-v[k].l>v[j].u-v[j].l)j=k;
 if(dep<maxdep && v[j].u-v[j].l>unit/B){
   auto l=v[j].l,h=v[j].u,mid=(l+h)>>1;
   I a[5];copy_n(v,5,a);
   a[j].u=mid;v[j].l=mid;
   cover(t,tables,a,dep+1,maxdep);
   cover(t,tables,v,dep+1,maxdep);
   return;
 }
 Box w;leaves++;
 int idx[5][2];
 for(int j=0;j<5;j++){
   // Round both endpoints to multiples of 2^-20, exactly representable.
   w.L[j]=float(v[j].l>>24);w.U[j]=float((v[j].u+(1<<24)-1)>>24);
   idx[j][0]=bin(v[j].u);idx[j][1]=bin(-v[j].l);
 }
 for(int z=0;z<40;z++){
   auto&a=tables[z];
   a.tab[idx[a.i][a.si]][idx[a.j][a.sj]].add(w);
 }
}
void build(){
 if(!mode)return;
 for(int u=0;u<nt;u++)if(T[u].m==5){
   int r=0;
   for(int j=1;j<5;j++)if(rot[u][j]<rot[u][r])r=j;
   offset[u]=r;
   if(r){chart[u]=chart[rot[u][r]];continue;}
   int c=chart[u]=cnt++;
   assert(c<3);
   int pos=0;
   for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)
    for(int a:{0,1})for(int b:{0,1})data[c][pos++].init(i,j,a,b);
   I v[5];copy_n(T[u].init,5,v);cover(T[u],data[c],v,0,mode);
   for(auto&a:data[c])a.accumulate();
 }
}
bool bound(int h,I*v){
 if(!mode)return true;
 int off=offset[h],idx[5][2];
 for(int j=0;j<5;j++){
   auto &t=v[(j+off)%5];idx[j][0]=bin(t.l);idx[j][1]=bin(-t.u);
 }
 Box w=data[chart[h]][0].tab[0][0];
 for(auto&a:data[chart[h]]){
   auto&b=a.tab[idx[a.i][a.si]][idx[a.j][a.sj]];
   for(int j=0;j<5;j++)w.L[j]=max(w.L[j],b.L[j]),w.U[j]=min(w.U[j],b.U[j]);
 }
 for(int j=0;j<5;j++)if(!merge(v[(j+off)%5],I(Int(w.L[j])*(1<<24),Int(w.U[j])*(1<<24))))return false;
 return true;
}
}
