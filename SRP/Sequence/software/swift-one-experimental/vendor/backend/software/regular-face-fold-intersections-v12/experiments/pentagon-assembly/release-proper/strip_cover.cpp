// Direct angular chart of the canonical C39 seven-bar strip. All exclusions use outward intervals.
#include "interval_kernel.hpp"
#include <array>
#include <chrono>
#include <set>
#include "jet_kernel.hpp"
#include "hinge_rules.hpp"

#include <deque>
#include <type_traits>
struct Empty{};struct Unknown{};
struct Tet{int p,a,b,c,d;};
vector<Tet> base_w,ext_w;
long long tally[9]={};I threshold;


template<class S> struct Chart {
using V=array<S,3>;
V add(V a,V b){V v;for(int i=0;i<3;++i)v[i]=a[i]+b[i];return v;}
V sub(V a,V b){V v;for(int i=0;i<3;++i)v[i]=a[i]-b[i];return v;}
V mul(S s,V a){V v;for(int i=0;i<3;++i)v[i]=s*a[i];return v;}
S dotp(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V crossp(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
S dist(V a,V b){auto d=sub(a,b);return sq(d[0])+sq(d[1])+sq(d[2]);}

S clamp(S a,double l,double u){if(!finite(a))throw Unknown{};if(a.l>u||a.u<l)throw Empty{};if(a.l>=l&&a.u<=u)return a;
 double lo=max(a.l,l),hi=min(a.u,u);if constexpr(is_same_v<S,I>) return S{lo,hi};else return J::natural(I{lo,hi});}
S rad(S a){if(!finite(a))throw Unknown{};if(a.u<0)throw Empty{};S s=rootI(a);if(!finite(s))throw Unknown{};return s;}
S pos(S a){if(!finite(a))throw Unknown{};if(a.u<=0)throw Empty{};if(a.l<=0)throw Unknown{};return a;}
S cs60,ss60,cs108,ss108,phi,K;
void constants(){cs60=C(.5);ss60=rad(C(.75));S sqrt5=rad(C(5));cs108=(C(1)-sqrt5)/C(4);ss108=rad(C(1)-sq(cs108));phi=(C(1)+sqrt5)/C(2);
 S k=ss60/(C(1)+cs60)*ss108/(C(1)+cs108);K=(C(1)-k)/(C(1)+k);}
pair<S,S> circle(S x,bool inv){S xx=sq(x),den=C(1)+xx;return {(inv?xx-C(1):C(1)-xx)/den,C(2)*x/den};}
pair<S,S> other(S x,bool inv){S xx=sq(x),k2=sq(K),den=inv?C(1)+k2*xx:xx+k2;return {(inv?C(1)-k2*xx:xx-k2)/den,C(2)*K*x/den};}
S natural(I a){if constexpr(is_same_v<S,I>)return a;else return J::natural(a);}
I circle_axis(V p,V e,int i){
 I x=e[i];if(!finite(x)||!finite(p[i]))return { -INF,INF };
 if(x.u<-1||x.l>1)throw Empty{};
 x.l=max(x.l,-1.);x.u=min(x.u,1.);
 I radicand=C(1)-sq(x);
 if(radicand.u<0)throw Empty{};
 // The exact radial side has length sqrt(3)/2 and is perpendicular to the known unit e.
 I width=I(ss60)*rootI(radicand);I base=I(p[i])+C(.5)*x;
 return base+I{-width.u,width.u};
}
V twin(V p,V q,V r,int sign){
 V e=sub(q,p),f=sub(r,p);I box[3];
 for(int i=0;i<3;i++){
  auto a=circle_axis(p,e,i),b=circle_axis(p,f,i);
  box[i]={max(a.l,b.l),min(a.u,b.u)};if(box[i].l>box[i].u)throw Empty{};
 }
 try{
  S d=clamp(dotp(e,f),-.5,1);
  S h=rad((C(1)+C(2)*d)/(C(2)*pos(C(1)-d)));
  V v=add(p,mul(C(1)/(C(1)+d),add(mul(C(.5),add(e,f)),mul(C(sign)*h,crossp(e,f)))));
  for(int i=0;i<3;i++){
   if(!finite(v[i]))throw Unknown{};
   v[i]=clamp(v[i],box[i].l,box[i].u);
  }
  return v;
 }catch(Unknown&){
  bad=false;return {natural(box[0]),natural(box[1]),natural(box[2])};
 }
}
V apex(V j,V i,V k,int sign,S &s,S &c){
 V e=sub(i,j),f=sub(k,j);S d=clamp(dotp(e,f),(cs60*cs108-ss60*ss108).l,(cs60*cs108+ss60*ss108).u);
 S g=pos(C(1)-sq(d)),a=cs60-d*cs108,b=cs108-d*cs60;
 S r=rad(C(1)-sq(d)-sq(cs60)-sq(cs108)+C(2)*d*cs60*cs108);
 // det(29-j, i-j, k-j) = sign*r, signed sine on hinge 29-j.
 s=clamp(C(sign)*r/(ss60*ss108),-1,1);c=clamp((cs60*cs108-d)/(ss60*ss108),-1,1);
 return add(j,mul(C(1)/g,add(add(mul(a,e),mul(b,f)),mul(C(sign)*r,crossp(e,f)))));
}

V P[40];uint64_t known=0;
void know(int k){known|=1ULL<<k;}
bool has(int k)const{return (known>>k)&1;}
void geometry(S u,S t,bool iu,bool it,int word){
 known=0;
 // Triangle [9,8,16] and the pentagon with 8-->9 and vertex 10 give positive
 // det(8-9,16-9,10-9). The convex contact on 24-->29 must have the same
 // sign in these coherent cycles, hence det(29-24,17-24,23-24)>0.
 if(!(word&4))throw Empty{};
 S c1,s1,c2,s2,ct,st;
 tie(c1,s1)=circle(u,iu);tie(c2,s2)=other(u,iu);tie(ct,st)=circle(t,it);
 P[9]={C(0),C(0),C(0)};P[16]={C(1),C(0),C(0)};P[8]={cs60,ss60,C(0)};P[24]={cs60,ss60*ct,ss60*st};
 P[10]={cs60*cs108-ss60*ss108*c2,ss60*cs108+cs60*ss108*c2,-ss108*s2};
 P[15]={C(1)-cs60*cs108+ss60*ss108*c1,ss60*cs108+cs60*ss108*c1,-ss108*s1};
 P[5]=add(P[8],mul(phi,sub(P[10],P[9])));P[2]=add(P[9],mul(phi,sub(P[5],P[10])));
 P[14]=add(P[8],mul(phi,sub(P[15],P[16])));P[4]=add(P[16],mul(phi,sub(P[14],P[15])));
 for(int k:{8,9,16,10,15,5,2,14,4,24})know(k);
 P[17]=twin(P[9],P[10],P[24],(word&1)?1:-1);
 know(17);
 // The generic chart chooses centers 15,16,24, and here they are 16,15,24.
 P[23]=twin(P[16],P[15],P[24],(word&2)?-1:1);
 know(23);
 S sj,cj;
 P[29]=apex(P[24],P[17],P[23],(word&4)?1:-1,sj,cj);
 know(29);
 if(sj.u<=0)throw Empty{};

 S den=C(1)-cj+sq(K)*(C(1)+cj);
 if(!finite(den))throw Unknown{};
 den=clamp(den,down(2*sq(K).l),2.0001); // cj in [-1,1], 0<K<1
 S ci=clamp((C(1)-cj-sq(K)*(C(1)+cj))/den,-1,1);
 S si=clamp(-C(2)*K*sj/den,-1,1);
 V e=sub(P[29],P[17]),L=mul(C(1)/ss60,sub(sub(P[24],P[17]),mul(cs60,e)));
 P[25]=add(P[17],add(mul(cs108,e),mul(ss108,add(mul(-ci,L),mul(si,crossp(e,L))))));
 know(25);
 S target=dist(P[10],P[25]);
 if(!finite(target))throw Unknown{};
 if(target.l>1||target.u<1)throw Empty{};
 P[31]=add(P[29],mul(phi,sub(P[25],P[17])));P[30]=add(P[17],mul(phi,sub(P[31],P[25])));
 P[34]=add(P[29],mul(phi,sub(P[23],P[24])));P[35]=add(P[24],mul(phi,sub(P[34],P[23])));
 know(35);for(int k:{31,30,34})know(k);
 if(bad)throw Unknown{};
}
bool inside(const Tet&t){
 if(!has(t.p)||!has(t.a)||!has(t.b)||!has(t.c)||!has(t.d))return false;
 // Heuristic only: a midpoint that misses never causes an exclusion.
 double mat[4][3];int vs[]={t.b,t.c,t.d,t.p};
 for(int i=0;i<4;i++)for(int k=0;k<3;k++)mat[i][k]=.5*(P[vs[i]][k].l+P[vs[i]][k].u-P[t.a][k].l-P[t.a][k].u);
 auto det3=[&](int i,int j,int k){auto x=mat[i],y=mat[j],z=mat[k];return
  x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0]);};
 double D=det3(0,1,2),B=det3(3,1,2),C=det3(0,3,2),E=det3(0,1,3),F=D-B-C-E;
 if(!(D>0&&B>0&&C>0&&E>0&&F>0)&&!(D<0&&B<0&&C<0&&E<0&&F<0))return false;
 auto difference=[&](int b){array<I,3> v;for(int k=0;k<3;k++)v[k]=I(P[b][k])-I(P[t.a][k]);return v;};
 auto cross=[](auto x,auto y){return array<I,3>{x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]};};
 auto dot=[](auto x,auto y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];};
 auto b=difference(t.b),c=difference(t.c),d=difference(t.d),p=difference(t.p);
 auto cd=cross(c,d);I det=dot(b,cd);if(!finite(det)||det.l<=0&&det.u>=0)return false;
 I x=dot(p,cd),y=dot(b,cross(p,d)),z=dot(b,cross(c,p)),w=det-x-y-z;
 if(det.l>0)return x.l>0&&y.l>0&&z.l>0&&w.l>0;
 return x.u<0&&y.u<0&&z.u<0&&w.u<0;
}
bool bad_links(){
 unsigned cache[sizeof(hinge_edges)/sizeof(*hinge_edges)]={};
 unsigned bad_direction=0;
 for(const auto& g:hinge_conditions){
  unsigned both=3;
  for(int k:g){
   if(k<0)break;
   if(!cache[k]){
    auto row=hinge_edges[k];int a=row[0],b=row[1],c=row[2],d=row[3];
    unsigned signs=0;
    if(has(a)&&has(b)&&has(c)&&has(d)){
      auto e=sub(P[b],P[a]),u=sub(P[c],P[a]),v=sub(P[d],P[a]);
      S det=dotp(crossp(e,u),v);
      if(finite(det)){if(det.u<=0)signs|=1;if(det.l>=0)signs|=2;}
    }
    cache[k]=4|signs;
   }
   both&=cache[k];if(!both)break;
  }
  bad_direction|=both;if(bad_direction==3)return true;
 }
 return false;
}
bool blocked(const vector<Tet>& ws){for(auto&w:ws)if(inside(w))return true;return bad_links();}

bool possible(S u,S t,int iu,int it,int word,int mode){
 bad=false;
 try{
  geometry(u,t,iu,it,word);
  if(mode==1){S d=dist(P[15],P[25]);if(finite(d)&&d.l>threshold.u){++tally[1];return false;}}
  if(blocked(base_w)){++tally[2];return false;} const auto original=known;
  
  for(int w=0;w<16;++w){
   bad=false;known=original;
   try{
    P[18]=twin(P[10],P[5],P[25],w&1?1:-1);know(18);P[28]=twin(P[23],P[15],P[34],w&2?1:-1);know(28);
    if(mode==4){S g=dist(P[18],P[28])-dist(P[14],P[31]);if(finite(g)&&g.u<0)continue;}
    P[19]=twin(P[25],P[18],P[31],w&4?1:-1);know(19);P[22]=twin(P[15],P[14],P[28],w&8?1:-1);know(22);
    S d=dist(P[19],P[22]);if(mode==0 && finite(d)&&d.u<threshold.l)continue;
    if(mode==2){S gap=d-dist(P[15],P[25]);if(finite(gap)&&gap.u<0)continue;}
    if(blocked(ext_w))continue;
    return true;
   }catch(Empty&){continue;}catch(Unknown&){if(!blocked(ext_w))return true;}
  }++tally[3];return false;
 }catch(Empty&){++tally[0];return false;}catch(Unknown&){return !blocked(base_w);}
}
};
int main(int argc,char**argv){
 if(argc!=5){cerr<<"usage: strip-cover max_depth witnesses frontier seconds\n";return 2;}
 int depth=stoi(argv[1]);double seconds=stod(argv[4]);if(depth<0||depth>40||seconds<0)return 2;
 ifstream ws(argv[2]);ofstream out(argv[3]);if(!ws||!out)return 2;
 Tet t;int ext;while(ws>>ext>>t.p>>t.a>>t.b>>t.c>>t.d){
   set<int> distinct{t.p,t.a,t.b,t.c,t.d};
   if((ext!=0&&ext!=1)||distinct.size()!=5||*distinct.begin()<0||*distinct.rbegin()>=40)return 2;
   (ext?ext_w:base_w).push_back(t);
 }
 if(!ws.eof()||base_w.empty())return 2;
 Chart<I> simple;Chart<J> jet;simple.constants();jet.constants();
 struct Cell{int iu,it,word,level;uint64_t x,y;};deque<Cell> queue;
 for(int iu:{0,1})for(int it:{0,1})for(int j=0;j<8;++j)queue.push_back({iu,it,j,0,0,0});
 unsigned long long visited=0,split=0,pending=0,resolved=0,held=0;
 int deepest=0,deepest_level_reported=-1;long double area=0;
 auto start=chrono::steady_clock::now();
 auto emit=[&](const Cell&b){out<<b.iu<<' '<<b.it<<' '<<b.word<<' '<<b.level<<' '<<b.x<<' '<<b.y<<'\n';++pending;area+=ldexp(1.,-2*b.level)/32.;};
 while(!queue.empty()){
  Cell b=queue.front();queue.pop_front();++visited;deepest=max(deepest,b.level);
  if(b.level>deepest_level_reported){
   cerr<<"depth "<<b.level<<", queue "<<queue.size()+1<<", visited "<<visited-1<<'\n';
   deepest_level_reported=b.level;
  }
  double unit=ldexp(1.,-b.level);
  I u{b.x*unit,(b.x+1)*unit},h{-1+2*b.y*unit,-1+2*(b.y+1)*unit};
  bool possible=simple.possible(u,h,b.iu,b.it,b.word,4);
  if(possible&&b.level>=6){
   bad=false;delta0=u-C((u.l+u.u)*.5);delta1=h-C((h.l+h.u)*.5);delta2=C(0);
   possible=jet.possible(variable(u,0),variable(h,1),b.iu,b.it,b.word,4);
  }
  if(!possible)++resolved;
  else if(b.level==depth){emit(b);++held;}
  else{++split;for(int i:{0,1})for(int j:{0,1})queue.push_back({b.iu,b.it,b.word,b.level+1,2*b.x+i,2*b.y+j});}
  if(seconds>0 && visited%4096==0 && chrono::duration<double>(chrono::steady_clock::now()-start).count()>seconds){
    while(!queue.empty()){emit(queue.front());queue.pop_front();}break;}
 }
 out.close();
 if(!out||32+3*split!=resolved+pending||visited!=resolved+split+held)return 3;
 cout<<"{\"source_cells\":32,\"visited\":"<<visited<<",\"split\":"<<split<<",\"excluded\":"<<resolved<<",\"pending\":"<<pending
    <<",\"deepest\":"<<deepest<<",\"pending_area_fraction\":"<<(double)area
    <<",\"range_exclusions\":"<<tally[0]<<",\"base_exposure_exclusions\":"<<tally[2]
    <<",\"extension_exclusions\":"<<tally[3]<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()
    <<",\"global_cover_complete\":"<<(pending==0?"true":"false")<<"}\n";
 return 0;
}
