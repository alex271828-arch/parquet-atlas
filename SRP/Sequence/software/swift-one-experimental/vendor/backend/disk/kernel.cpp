// Propagate regular faces, two physical hinges, and signed sphere choices.
// Every failed interval pivot retains the offered branch.
#include "arms.cpp"
#include <vector>
#include <algorithm>
#include <limits>
namespace fp {
using namespace arm;
struct Row { int k,i,j,l; I a,b,z; };
struct Circle {int u,v,w; I len1,len2,b,c;};
struct Distance {int a,b;I d;};
struct Extra {int center,a,b,c;};
struct Coplanar {int a,b,c,d;};
struct Panel {std::vector<int> vs;std::vector<std::pair<int,int>> es;};
struct Move{
 bool surface_fold=false;
 int kind=0,a=-1,b=-1,c=-1,t=-1,h=-1,norm0=-1,norm1=-1,norm2=-1;
 I k,low,high,len1,len2,beta,gamma,radius;
 std::vector<Row> add;std::vector<Distance> bars;
 std::vector<Circle> feasible;std::vector<Extra> needed;
 std::vector<Coplanar> coplanar;
 std::vector<Panel> panels;
};
struct ContinuationLimit{int nesting,budget;};
struct Program{
 std::vector<Move> steps;int n,tracked;
 int height_depth=0,azimuth_depth=0;
 std::vector<ContinuationLimit> passes={{1,8192}};
};
// A limit controls work, never geometry: exhaustion retains the offered mask.
// One budget belongs to one original chart cell, including restarted covers.
struct ContinuationWork{
 int remaining,max_auxiliary;
 bool take(){if(remaining<=0)return false;--remaining;return true;}
};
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
 // Equal distances from four anchors to two distinct vertex labels force
 // the anchors into their perpendicular-bisector plane. The compiler proves
 // those exact hypotheses. This determinant uses no division or rank guess.
 for(auto q:a.coplanar){
   A determinant=dp(neg(x[q.a],x[q.d]),cp(neg(x[q.b],x[q.d]),neg(x[q.c],x[q.d])));
   if(nonzero(determinant.range))return false;
 }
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
#ifdef SRP_MAPPED_CHART
#include "projection.hpp"
#endif
struct Evaluation{
 const Program& m;Pos p;AC ang[2];int stop;
 I domains[2];int charts[2];
 ContinuationWork* work=nullptr;int auxiliary=0;bool restarted=false;
 int forced_stage=-1,forced_sign=0;A forced_height;
 bool using_fold=false;AC forced_fold;

 bool can_continue()const{
   return work && work->remaining>0 && auxiliary<work->max_auxiliary &&
          (m.height_depth>0 || m.azimuth_depth>0);
 }
 bool take(){return !auxiliary || (work && work->take());}
 // Prefix positions survive every nested branch and return, including caps.
 struct ContinuationScope{
   Evaluation& ev;Pos saved;
   explicit ContinuationScope(Evaluation& e):ev(e),saved(e.p){++ev.auxiliary;}
   ~ContinuationScope(){ev.p=std::move(saved);--ev.auxiliary;}
 };
 // Only the first auxiliary variable may use affine symbol 2. Further
 // variables use interval coefficients, an independent product superset.
 A auxiliary_parameter(I slab)const{
   return auxiliary==1&&!restarted?independent(slab,2):A(slab);
 }

 // Delta = c + a*e0 + b*e1 + h*e2 + r throughout this original chart.
 // On H^2=Delta, solve this affine inclusion for either original parameter,
 // keeping the entire other parameter and the entire height slab independent.
 uint64_t conditioned(int stage,uint64_t mask,const A& delta,const A& target,
                      int sign,const A& h,bool angle=false,AC rotation={}){
   // Reconstructing from the original chart may not forget an outer slab or
   // circle. A conditioned restart is therefore only an outermost operation.
   if(auxiliary!=1 || restarted || !take())return mask;
   const I slopes[]={delta.a,delta.b};
   auto separation=[](I x){return nonzero(x)?std::min(std::abs(x.l),std::abs(x.h)):0.;};
   int pivot=separation(slopes[0])>=separation(slopes[1])?0:1;
   if(!nonzero(slopes[pivot]))return mask;
   int other=1-pivot;I unit(-1,1);
   A eps[2];
   eps[other]=independent(unit,other);
   const I remainder=delta.r+ball(magnitude(delta.h));
   eps[pivot]=(target-A(delta.c)-A(remainder)-A(slopes[other])*eps[other])/A(slopes[pivot]);
   if(!clip(eps[pivot],unit))return 0;
   AC recharted[2];
   for(int j=0;j<2;j++){
     A t0=independent(domains[j],j);
     A t=A(t0.c)+A(j==0?t0.a:t0.b)*eps[j];
     if(!clip(t,domains[j]))return 0;
     recharted[j]=trig_a(t,charts[j]);
   }
   Evaluation tightened{m,Pos(m.n),{recharted[0],recharted[1]},stop,
                        {domains[0],domains[1]},{charts[0],charts[1]}};
   tightened.work=work;tightened.auxiliary=1;tightened.restarted=true;
   tightened.forced_stage=stage;tightened.forced_sign=sign;tightened.forced_height=h;
   tightened.using_fold=angle; tightened.forced_fold=rotation;
   return tightened.go(0,mask);
 }

 uint64_t height_slabs(int i,uint64_t mask,const Move& move,const Ray& ray,int sign,I slab,int depth){
   if(!mask)return 0;
   if(!take())return mask;
   A h=auxiliary_parameter(slab);
   P y=sum(ray.foot,times(A(sign)*h,ray.normal));
   for(auto& x:y)if(!clip(x,any))return 0;
   p[move.t]=sum(p[move.a],times(A(move.radius),y));
   uint64_t rest=checks(move,p)?go(i+1,mask):0;
   if(rest)rest=conditioned(i,rest,ray.h2,square(h),sign,h);
   if(!rest||depth>=m.height_depth)return rest;
   double mid=(slab.l+slab.h)/2;
   if(!(slab.l<mid&&mid<slab.h))return rest;
   uint64_t left=height_slabs(i,rest,move,ray,sign,{slab.l,mid},depth+1);
   return left|height_slabs(i,rest&~left,move,ray,sign,{mid,slab.h},depth+1);
 }
 // A parallel or nearly parallel pair of center rays can leave a circle
 // of tips. About the first unit ray u every candidate is beta*u +
 // sqrt(1-beta^2)*(cos(phi)*e + sin(phi)*f). Test both whole-circle charts.
 uint64_t azimuth_arc(int i,uint64_t mask,const Move& a,const P& u,const P& v,
                      const P& e,const P& f,int chart,int depth,int k){
   if(!mask)return 0;
   if(!take())return mask;
   AC rotation=trig_a(A(tc(k,depth)),chart);
   P yz=sum(times(rotation.c,e),times(rotation.s,f));
   P y=sum(times(A(a.beta),u),times(A(root(one-sq(a.beta))),yz));
   if(empty(cut(dp(y,v).range,a.gamma)))return 0;
   // Form the small difference before projection near coincident centres.
   // These are the same two prescribed projections, without cancellation
   // between independently enclosed large scalar terms.
   if(empty(cut(dp(y,neg(v,u)).range,a.gamma-a.beta)) ||
      empty(cut(dp(y,sum(v,u)).range,a.gamma+a.beta)))return 0;
   if(a.h<m.tracked){
     int side=sign(dp(cp(u,v),y).range);
     if(side)mask&=masks[a.h][side>0];
     if(!mask)return 0;
   }
   p[a.t]=sum(p[a.a],times(A(a.radius),y));
   uint64_t rest=checks(a,p)?go(i+1,mask):0;
   if(!rest||depth>=m.azimuth_depth)return rest;
   uint64_t left=azimuth_arc(i,rest,a,u,v,e,f,chart,depth+1,2*k);
   return left|azimuth_arc(i,rest&~left,a,u,v,e,f,chart,depth+1,2*k+1);
 }

 uint64_t azimuth_cover(int i,uint64_t mask,const Move& a,const P& u,const P& v){
   if(m.azimuth_depth<=0 || !can_continue())return mask;
   int j=0;
   for(int k=1;k<3;k++)if(magnitude(u[k].range)<magnitude(u[j].range))j=k;
   A norm2=A(1)-square(u[j]);
   if(norm2.range.l<=0)return mask;
   P axis={0,0,0};axis[j]=A(1);
   P e=times(A(1)/sqrt_real(norm2),cp(u,axis)),f=cp(u,e);
   ContinuationScope scope(*this);
   uint64_t kept=azimuth_arc(i,mask,a,u,v,e,f,0,0,0);
   kept|=azimuth_arc(i,mask&~kept,a,u,v,e,f,1,0,0);
   return kept;
 }
 // If a contact/reflection denominator cannot be separated from zero, cover
 // only its one missing point. Its defining equations below are polynomial,
 // so they remain necessary at every singular limit. This is not a new
 // whole-body parameterization: later moves use the existing construction.
 uint64_t point_box(int i,uint64_t mask,const Move& a,const P& centre,I scale,
                    const std::array<I,3>& cube,int depth){
   if(!mask)return 0;
   if(!take())return mask;
   P y={A(cube[0]),A(cube[1]),A(cube[2])};
   P z=sum(centre,times(A(scale),y));
   if(a.kind==3){
     P old=neg(p[a.b],p[a.t]),u=neg(p[a.a],p[a.t]),v=neg(p[a.c],p[a.t]);
     P axis=sum(u,v);A den=A(2)+A(2)*dp(u,v);
     if(!clip(den,n2(axis).range)||!clip(den,{a.low.l,a.high.h}))return 0;
     if(empty(cut(n2(y).range,one)))return 0;
     if(nonzero((dp(y,u)-dp(old,v)).range) ||
        nonzero((dp(y,v)-dp(old,u)).range))return 0;
     P residual=neg(times(den,sum(y,old)),times(A(a.k),axis));
     for(const auto& q:residual)if(nonzero(q.range))return 0;
     if(a.h){if(nonzero(distance(z,p[a.norm0]).range))return 0;}
     else p[a.norm0]=z;
   }else{
     P old=p[a.h],n=cp(neg(p[a.b],p[a.a]),neg(p[a.c],p[a.a]));
     A den=n2(n),height=dp(neg(old,p[a.a]),n);
     for(int anchor:{a.a,a.b,a.c})
       if(nonzero((distance(z,p[anchor])-distance(old,p[anchor])).range))return 0;
     P residual=sum(times(den,neg(z,old)),times(A(2)*height,n));
     for(const auto& q:residual)if(nonzero(q.range))return 0;
     p[a.t]=z;
   }
   for(auto r:a.add)
     p[r.k]=sum(p[r.i],sum(times(A(r.a),neg(p[r.j],p[r.i])),times(A(r.b),neg(p[r.l],p[r.i]))));
   uint64_t rest=checks(a,p)?go(i+1,mask):0;
   if(!rest || depth>=std::max(m.height_depth,m.azimuth_depth))return rest;
   int axis=0;
   for(int j=1;j<3;j++)if(cube[j].h-cube[j].l>cube[axis].h-cube[axis].l)axis=j;
   double mid=(cube[axis].l+cube[axis].h)/2;
   if(!(cube[axis].l<mid && mid<cube[axis].h))return rest;
   auto left=cube,right=cube;left[axis].h=mid;right[axis].l=mid;
   uint64_t kept=point_box(i,rest,a,centre,scale,left,depth+1);
   return kept|point_box(i,rest&~kept,a,centre,scale,right,depth+1);
 }
 uint64_t point_cover(int i,uint64_t mask,const Move& a){
   if(!can_continue())return mask;
   P centre=p[a.kind==3?a.t:a.a];I scale=one;
   if(a.kind==6){
     // Reflection preserves the distance to its first centre. The outward
     // upper endpoint bounds every coordinate, even when its plane collapses.
     I radius=root(distance(p[a.h],centre).range);
     if(empty(radius)||!std::isfinite(radius.h)||radius.h<0)return mask;
     scale=I(radius.h);
   }
   ContinuationScope scope(*this);
   return point_box(i,mask,a,centre,scale,{any,any,any},0);
 }
#include "third_fold.hpp"
 uint64_t go(int i,uint64_t mask){
  if(!mask)return 0;
  if(!take())return mask;
#ifdef SRP_MAPPED_CHART
  if(port_active&&!port_pass(i,p))return 0;
#endif
  if(i==int(m.steps.size()) || i>stop)return mask;
  const auto& a=m.steps[i];
  if(a.kind==0)for(auto r:a.add)p[r.k]={A(r.a),A(r.b),0};
  else if(a.kind==5){for(auto r:a.add)p[r.k]={A(r.a),A(r.b),A(r.z)};}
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
    if(den.range.l<=0)return point_cover(i,mask,a);
    P z=sum(p[a.t],neg(times(A(a.k)/den,axis),neg(p[a.b],p[a.t])));
    if(a.h){if(nonzero(distance(z,p[a.norm0]).range))return 0;}else p[a.norm0]=z;
    for(auto r:a.add)p[r.k]=sum(p[r.i],sum(times(A(r.a),neg(p[r.j],p[r.i])),times(A(r.b),neg(p[r.l],p[r.i]))));
  }else if(a.kind==6){
    // Proper reflection: the compiler proves identical prescribed radii to
    // three noncollinear centres. The coincident point has a distinct label.
    P n=cp(neg(p[a.b],p[a.a]),neg(p[a.c],p[a.a]));
    A den=n2(n);
    if(!clip(den,{std::max(0.,a.low.l),std::numeric_limits<double>::infinity()}))return 0;
    if(den.range.l<=0)return point_cover(i,mask,a);
    A height=dp(neg(p[a.h],p[a.a]),n);
    p[a.t]=neg(p[a.h],times(A(2)*height/den,n));
    for(auto r:a.add)p[r.k]=sum(p[r.i],sum(times(A(r.a),neg(p[r.j],p[r.i])),times(A(r.b),neg(p[r.l],p[r.i]))));
  }else{
    P u=times(A(1)/A(a.len1),neg(p[a.b],p[a.a])),v=times(A(1)/A(a.len2),neg(p[a.c],p[a.a]));
    Ray r=rays(u,v,a.beta,a.gamma);
    if(r.state<0)return 0;if(!r.state)return azimuth_cover(i,mask,a,u,v);
    if(i==forced_stage && using_fold){
      if(a.h<m.tracked)mask&=masks[a.h][forced_sign>0];
      P y;
      if(!mask || !fold_tip(a,u,v,forced_fold,y))return 0;
      p[a.t]=sum(p[a.a],times(A(a.radius),y));
      return checks(a,p)?go(i+1,mask):0;
    }
    if(i==forced_stage){
      if(empty(cut(sq(forced_height.range),r.h2.range)))return 0;
      if(a.h<m.tracked)mask&=masks[a.h][forced_sign>0];
      if(!mask)return 0;
      P y=sum(r.foot,times(A(forced_sign)*forced_height,r.normal));
      for(auto& x:y)if(!clip(x,any))return 0;
      p[a.t]=sum(p[a.a],times(A(a.radius),y));
      return checks(a,p)?go(i+1,mask):0;
    }
    uint64_t kept=0;
    for(int s=0;s<2;s++){
       uint64_t offer=mask&~kept;
       if(a.h<m.tracked)offer &= masks[a.h][s];
       if(!offer)continue;
       if(m.height_depth>0&&can_continue()){
         I h=root(r.h2.range);
         // This threshold selects work only. Both signs and the entire closed
         // height interval are retained whichever evaluation method is used.
         if((h.l<=0||h.h-h.l>.03*h.h)&&h.h-h.l>1e-9){
           ContinuationScope scope(*this);
           if(a.surface_fold)kept|=fold_cover(i,offer,a,u,v,s?1:-1);
           else kept|=height_slabs(i,offer,a,r,s?1:-1,h,0);
           continue;
         }
       }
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
// Set before screening starts. Other registered programs keep their own mode.
extern "C" void set_height_depth(int id,int depth){fp::programs[id].height_depth=depth;}
extern "C" void set_azimuth_depth(int id,int depth){fp::programs[id].azimuth_depth=depth;}
extern "C" void set_continuation_limits(int id,int nesting,int budget){
 fp::programs[id].passes={{std::max(0,nesting),std::max(0,budget)}};
}
extern "C" void clear_continuation_passes(int id){fp::programs[id].passes.clear();}
extern "C" void add_continuation_pass(int id,int nesting,int budget){
 fp::programs[id].passes.push_back({std::max(0,nesting),std::max(0,budget)});
}
extern "C" void mark_surface_fold(int id){fp::programs[id].steps.back().surface_fold=true;}
extern "C" void add_move(int id,const int* v,const double* k){
 using namespace fp;Move m; m.kind=v[0];m.a=v[1];m.b=v[2];m.c=v[3];m.t=v[4];m.h=v[5];m.norm0=v[6];m.norm1=v[7];m.norm2=v[8];
 I* vals[]={&m.k,&m.low,&m.high,&m.len1,&m.len2,&m.beta,&m.gamma,&m.radius};
 for(int j=0;j<8;j++)*vals[j]={k[2*j],k[2*j+1]};
 programs[id].steps.push_back(m);
}
extern "C" void row(int id,int k,int i,int j,int l,double al,double ah,double bl,double bh){fp::programs[id].steps.back().add.push_back({k,i,j,l,{al,ah},{bl,bh}});}
extern "C" void bar(int id,int a,int b,double lo,double hi){fp::programs[id].steps.back().bars.push_back({a,b,{lo,hi}});}
extern "C" void extra(int id,int o,int a,int b,int c){fp::programs[id].steps.back().needed.push_back({o,a,b,c});}
extern "C" void coplanar(int id,int a,int b,int c,int d){fp::programs[id].steps.back().coplanar.push_back({a,b,c,d});}
extern "C" void circle(int id,int u,int v,int w,const double* s){fp::programs[id].steps.back().feasible.push_back({u,v,w,{s[0],s[1]},{s[2],s[3]},{s[4],s[5]},{s[6],s[7]}});}
extern "C" void panel(int id,const int* f,int n,const int* e,int k){
 fp::Panel p;p.vs.assign(f,f+n);for(int i=0;i<k;i++)p.es.emplace_back(e[2*i],e[2*i+1]);fp::programs[id].steps.back().panels.push_back(std::move(p));
}
// Only the externally supplied chart cells use uint64 indices. For
// 0<=depth<=28 and index<2^depth, both endpoint numerators have at most
// 29 bits. Conversion, power-of-two scaling and subtraction are exact in
// IEEE binary64. Internal azimuth/height covers retain their small-depth tc.
static I dyadic_cell(uint64_t index,int depth){
 const double width=std::ldexp(2.,-depth);
 return {-1.+width*double(index),-1.+width*double(index+uint64_t(1))};
}
extern "C" void screen(int id,int n,int depth,int upto,uint64_t* rows){
 using namespace fp;const auto& pg=programs[id];
 // Unsupported depth or malformed cells retain the original mask as OPEN.
 if(depth<0 || depth>28)return;
 const uint64_t count=uint64_t(1)<<depth;
 for(int j=0;j<n;j++,rows+=5){
   if(rows[0]>1 || rows[1]>1 || rows[2]>=count || rows[3]>=count)continue;
   const I first_domain=dyadic_cell(rows[2],depth);
   const I second_domain=dyadic_cell(rows[3],depth);
   AC first=trig_a(independent(first_domain,0),rows[0]),second=trig_a(independent(second_domain,1),rows[1]);
   // Each pass starts from the same original cell, carrying only the words
   // retained by all preceding passes. More expensive work cannot undo an
   // inexpensive exclusion. Empty/zero-budget passes cannot exclude by cap.
   for(const auto& pass:pg.passes){
     if(!rows[4])break;
     Evaluation ev{pg,Pos(pg.n),{first,second},upto,
                   {first_domain,second_domain},{int(rows[0]),int(rows[1])}};
     ContinuationWork work{pass.budget,pass.nesting};ev.work=&work;
     rows[4]=ev.go(0,rows[4]);
   }
 }
}

extern "C" void fixed_row(int id,int k,double xl,double xh,double yl,double yh,double zl,double zh){fp::programs[id].steps.back().add.push_back({k,-1,-1,-1,{xl,xh},{yl,yh},{zl,zh}});}
