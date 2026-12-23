// Propagate regular faces, two physical hinges, and signed sphere choices.
// Every failed interval pivot retains the offered branch.
#include "arms.cpp"
#include <vector>
#include <algorithm>
namespace fp {
using namespace arm;
struct Row { int k,i,j,l; I a,b; };
struct Circle {int u,v,w; I len1,len2,b,c;};
struct Distance {int a,b;I d;};
struct Extra {int center,a,b,c;};
struct Panel {std::vector<int> vs;std::vector<std::pair<int,int>> es;};
struct Move{
 int kind=0,a=-1,b=-1,c=-1,t=-1,h=-1,norm0=-1,norm1=-1,norm2=-1;
 I k,low,high,len1,len2,beta,gamma,radius;
 std::vector<Row> add;std::vector<Distance> bars;
 std::vector<Circle> feasible;std::vector<Extra> needed;
 std::vector<Panel> panels;
};
struct Program{std::vector<Move> steps;int n,tracked;};
static std::vector<Program> programs;
using Pos=std::vector<P>;
static V box(P p){return {p[0].range,p[1].range,p[2].range};}
static int sign(I q){return (q.l>0)-(q.h<0);}
static bool crossing(const Pos& x,const Panel& p){
 const auto &f=p.vs;V o=box(x[f[0]]);
 V n=cross(minus(box(x[f[1]]),o),minus(box(x[f[2]]),o));
 for(auto [i,j]:p.es){
  V u=box(x[i]),v=box(x[j]);
  if(sign(dot(n,minus(u,o)))*sign(dot(n,minus(v,o)))!=-1)continue;
  V e=minus(v,u);int common=0;
  for(unsigned k=0;k<f.size();k++){
    int s=sign(dot(e,cross(minus(box(x[f[k]]),u),minus(box(x[f[(k+1)%f.size()]]),u))));
    if(!s || (common&&common!=s)){common=0;break;}common=s;
  }
  if(common)return true;
 }
 return false;
}
static bool checks(const Move& a,const Pos& x){
 for(auto b:a.bars)if(empty(cut(distance(x[b.a],x[b.b]).range,b.d)))return false;
 for(auto& t:a.feasible){
   // Two projections on unit radii define a triangle of rays at a known center.
   I g=(sq(t.len1)+sq(t.len2)-distance(x[t.v],x[t.w]).range)/(I(2)*t.len1*t.len2);
   I radius=root((I(1)-sq(t.b))*(I(1)-sq(t.c)));
   if(empty(cut(g,(t.b*t.c)+I(-radius.h,radius.h))))return false;
 }
 for(auto t:a.needed){
   P p=neg(x[t.a],x[t.center]), q=neg(x[t.b],x[t.center]), w=neg(x[t.c],x[t.center]);
   A g=dp(p,q);if(!clip(g,{-.5,1}))return false;
   A S=dp(sum(p,q),w)-(A(1)+g)*n2(w),T=dp(cp(p,q),w);
   if(nonzero(((A(1)-g)*square(S)-A(2)*(A(1)+A(2)*g)*square(T)).range))return false;
 }
 for(const auto& panel:a.panels)if(crossing(x,panel))return false;
 return true;
}
static uint64_t masks[6][2];
struct Evaluation{
 const Program& m;Pos p;AC ang[2];int stop;
 uint64_t go(int i,uint64_t mask){
  if(!mask || i==int(m.steps.size()) || i>stop)return mask;
  const auto& a=m.steps[i];
  if(a.kind==0)for(auto r:a.add)p[r.k]={A(r.a),A(r.b),0};
  else if(a.kind==1){
    P E=neg(p[a.b],p[a.a]),N=times(A(a.k),cp(neg(p[a.norm1],p[a.norm0]),neg(p[a.norm2],p[a.norm1])));
    for(auto& z:N)if(!clip(z,any))return 0;
    P M=neg(times(ang[a.h].c,N),times(ang[a.h].s,cp(E,N)));
    P Y=cp(M,times(A(-1),E));for(auto& z:Y)if(!clip(z,any))return 0;
    for(auto r:a.add)p[r.k]=sum(p[a.b],sum(times(A(-r.a),E),times(A(r.b),Y)));
  }else if(a.kind==2){
    for(auto r:a.add)p[r.k]=sum(p[r.i],sum(times(A(r.a),neg(p[r.j],p[r.i])),times(A(r.b),neg(p[r.l],p[r.i]))));
  }else if(a.kind==3){
    P u=neg(p[a.a],p[a.t]),v=neg(p[a.c],p[a.t]),axis=sum(u,v);
    A den=A(2)+A(2)*dp(u,v);
    if(!clip(den,n2(axis).range)||!clip(den,{a.low.l,a.high.h}))return 0;
    if(den.range.l<=0)return mask;
    P z=sum(p[a.t],neg(times(A(a.k)/den,axis),neg(p[a.b],p[a.t])));
    if(a.h){if(nonzero(distance(z,p[a.norm0]).range))return 0;}else p[a.norm0]=z;
    for(auto r:a.add)p[r.k]=sum(p[r.i],sum(times(A(r.a),neg(p[r.j],p[r.i])),times(A(r.b),neg(p[r.l],p[r.i]))));
  }else{
    P u=times(A(1)/A(a.len1),neg(p[a.b],p[a.a])),v=times(A(1)/A(a.len2),neg(p[a.c],p[a.a]));
    Ray r=rays(u,v,a.beta,a.gamma);
    if(r.state<0)return 0;if(!r.state)return mask;
    uint64_t kept=0;
    for(int s=0;s<2;s++){
       uint64_t offer=mask&~kept;
       if(a.h<m.tracked)offer &= masks[a.h][s];
       if(!offer)continue;
       p[a.t]=sum(p[a.a],times(A(a.radius),signray(r,s?1:-1)));
       if(checks(a,p))kept|=go(i+1,offer);
    }
    return kept;
  }
  return checks(a,p)?go(i+1,mask):0;
 }
};
}
extern "C" int start_program(int n,int tracked){
 for(int bit=0;bit<6;bit++)for(int word=0;word<64;word++)fp::masks[bit][(word>>bit)&1]|=uint64_t(1)<<word;
 fp::programs.push_back({{},n,tracked});return fp::programs.size()-1;
}
extern "C" void add_move(int id,const int* v,const double* k){
 using namespace fp;Move m; m.kind=v[0];m.a=v[1];m.b=v[2];m.c=v[3];m.t=v[4];m.h=v[5];m.norm0=v[6];m.norm1=v[7];m.norm2=v[8];
 I* vals[]={&m.k,&m.low,&m.high,&m.len1,&m.len2,&m.beta,&m.gamma,&m.radius};
 for(int j=0;j<8;j++)*vals[j]={k[2*j],k[2*j+1]};
 programs[id].steps.push_back(m);
}
extern "C" void row(int id,int k,int i,int j,int l,double al,double ah,double bl,double bh){fp::programs[id].steps.back().add.push_back({k,i,j,l,{al,ah},{bl,bh}});}
extern "C" void bar(int id,int a,int b,double lo,double hi){fp::programs[id].steps.back().bars.push_back({a,b,{lo,hi}});}
extern "C" void extra(int id,int o,int a,int b,int c){fp::programs[id].steps.back().needed.push_back({o,a,b,c});}
extern "C" void circle(int id,int u,int v,int w,const double* s){fp::programs[id].steps.back().feasible.push_back({u,v,w,{s[0],s[1]},{s[2],s[3]},{s[4],s[5]},{s[6],s[7]}});}
extern "C" void panel(int id,const int* f,int n,const int* e,int k){
 fp::Panel p;p.vs.assign(f,f+n);for(int i=0;i<k;i++)p.es.emplace_back(e[2*i],e[2*i+1]);fp::programs[id].steps.back().panels.push_back(std::move(p));
}
extern "C" void screen(int id,int n,int depth,int upto,uint64_t* rows){
 using namespace fp;const auto& pg=programs[id];
 for(int j=0;j<n;j++,rows+=5){
   AC first=trig_a(independent(tc(rows[2],depth),0),rows[0]),second=trig_a(independent(tc(rows[3],depth),1),rows[1]);
   Evaluation ev{pg,Pos(pg.n),{first,second},upto};
   rows[4]=ev.go(0,rows[4]);
 }
}
