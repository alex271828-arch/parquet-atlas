// Full compact square for a selected paired-contact pentagon program.
#include "interval_kernel.hpp"
#include "jet_kernel.hpp"
#include <deque>
#include <cstdlib>
struct Box {int level;uint64_t x,y;uint32_t masks;};
static bool override_box=false;
static I direct_box[2];
static constexpr uint32_t full=0xffffffffu;
static I phi,s60,c108,s108;
static uint64_t visits=0, fast_eval=0, jet_eval=0, root_eval=0, newton_excluded=0, cert_count=0;
static ofstream certificates;
static bool record_roots=true, free_height=false;
static int split_step=-1,part=0;
static constexpr int Parts=8;
static unsigned long long split_tests=0;
template<class S> struct V {S x,y,z;};
template<class S> V<S> operator+(V<S> a,V<S> b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
template<class S> V<S> operator-(V<S> a,V<S> b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
template<class S> V<S> operator*(S k,V<S> a){return {k*a.x,k*a.y,k*a.z};}
template<class S> S dot(V<S> a,V<S> b){return a.x*b.x+a.y*b.y+a.z*b.z;}
template<class S> S norm(V<S> a){return sq(a.x)+sq(a.y)+sq(a.z);}
template<class S> V<S> cross(V<S> a,V<S> b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
template<class S> S fixed(double x){return S(C(x));}
bool missed(I a,I b){return finite(a)&&finite(b)&&(a.u<b.l||b.u<a.l);}
bool missed(J a,I b){return missed(a.value(),b);}
static I interval(uint64_t i,int d){return {ldexp(double(i),-d),ldexp(double(i+1),-d)};}
inline I box_interval(const Box& b,int j){return override_box?direct_box[j]:interval(j?b.y:b.x,b.level);}
template<class S> S seed(I x,int axis);
template<> I seed<I>(I x,int){return x;}
template<> J seed<J>(I x,int axis){return variable(x,axis);}

template<class S> V<S> unit_tip(V<S> a,V<S> b,S t,int sign=1) {
    auto r=fixed<S>(1)-t;
    auto den=sq(r)+sq(t);
    // s²+(1-s)² is bounded below by 1/2, including at both ends.
    if(den.l<.5)den.l=.5;
    auto co=(sq(r)-sq(t))/den,si=fixed<S>(2)*t*r/den;
    auto e=b-a;
    return fixed<S>(.5)*(a+b)+S(s60)*V<S>{co*e.y,-co*e.x,fixed<S>(sign)*si};
}
template<class S> V<S> half_turn(V<S> a,V<S> b,V<S> d) {
    auto sum=b+d;auto den=norm(sum);
    auto cosa=C(.5)+c108;
    // a is a unit ray with a.(b+d)=cos60+cos108 on the proper sheet.
    return (S(C(2)*cosa)/den)*sum-a;
}
// d=1-|b-c|²/2 is exact on the simultaneous geometric fiber. The
// normalized difference stays bounded even where admissibility excludes b=c.
inline I height(I rad, int) {return rootI(rad);}
inline J height(J rad,int stage) {
    if(rad.l>0 && split_step!=stage)return rootI(rad);
    I range=rootI(rad.value());
    if(!finite(range))return J::natural(range);
    if(split_step==stage){
        double lo=range.l, hi=range.u;
        // The same binary64 partition endpoints are used on both sides.
        auto edge=[&](int i){return i==0?lo:(i==Parts?hi:lo+(hi-lo)*(double(i)/Parts));};
        range={edge(part),edge(part+1)};
    }
    // Hold this extra variable fixed through the remaining expression.
    // Its whole range is also used at the midpoint. K can exclude the entire
    // family, but an existence/uniqueness test must not use this derivative.
    free_height=true;
    return J(range);
}
template<class S> V<S> terminal_transfer(V<S> a,V<S> b,V<S> d) {
    return half_turn(a,b,d);
}
template<class S> bool lift(V<S> a,V<S> b,V<S> c,V<S> out[2],int stage){
    ++root_eval;
    V<S> B=b-a,D=c-a,diff=c-b;
    S q=fixed<S>(.5)*norm(diff);
    if(finite(q)&&q.l>1.5)return false;
    S den=fixed<S>(2)-q,rad=fixed<S>(1.5)-q;
    if(!finite(den)||den.l<=0){bad=true;return true;}
    S h=height(rad,stage);
    V<S> e;
    if(q.l>0){
        S inv=fixed<S>(1)/rootI(q);
        e=inv*diff;
    }else{
        free_height=true;
        S co(I{-1.415,1.415});
        e={co,co,co};
    }
    V<S> base=a+(fixed<S>(.5)/den)*(B+D);
    V<S> off=(h/den)*cross(B,e);
    out[0]=base+off;out[1]=base-off;
    return true;
}
// 0 means unresolved, -1 means excluded, 1 means one isolated root on the sheet.
static int contract(I,I,const Box&,int){return 0;}
static int contract(J F,J G,const Box& b,int mask) {
    if(!F.smooth||!G.smooth) return 0;
    I jac[2][2]={{F.d0,F.d1},{G.d0,G.d1}};
    double m[2][2];for(int k=0;k<2;++k)for(int j=0;j<2;++j)m[k][j]=(jac[k][j].l+jac[k][j].u)*.5;
    double div=m[0][0]*m[1][1]-m[0][1]*m[1][0];
    if(!isfinite(div)||div==0)return 0;
    double a[2][2]={{m[1][1]/div,-m[0][1]/div},{-m[1][0]/div,m[0][0]/div}};
    I input[2]={box_interval(b,0),box_interval(b,1)};
    I delta[2]={delta0,delta1};
    I K[2];double lip=0;
    for(int k=0;k<2;++k){
        K[k]=C((input[k].l+input[k].u)*.5)-C(a[k][0])*F.p-C(a[k][1])*G.p;
        I row=C(0);
        for(int j=0;j<2;++j){
            I h=C(k==j?1:0)-C(a[k][0])*jac[0][j]-C(a[k][1])*jac[1][j];
            K[k]=K[k]+h*delta[j];row=row+C(max(abs(h.l),abs(h.u)))*(C(input[j].u)-C(input[j].l))/(C(input[k].u)-C(input[k].l));
        }
        lip=max(lip,row.u);
    }
    
    if(bad){bad=false;return 0;}
    if(missed(K[0],input[0])||missed(K[1],input[1])){++newton_excluded;return -1;}
    if(record_roots && !free_height && lip<1 && K[0].l>input[0].l && K[0].u<input[0].u
             && K[1].l>input[1].l && K[1].u<input[1].u){
        certificates<<setprecision(17)<<b.level<<' '<<b.x<<' '<<b.y<<' '<<mask<<' '<<lip<<' '
          <<K[0].l<<' '<<K[0].u<<' '<<K[1].l<<' '<<K[1].u<<' '<<a[0][0]<<' '<<a[0][1]<<' '
          <<a[1][0]<<' '<<a[1][1]<<'\n';
        ++cert_count;return 1;
    }
    return 0;
}
static uint32_t group(unsigned bit,unsigned sign){uint32_t val=0;for(unsigned k=0;k<32;++k)if(((k>>bit)&1)==sign)val|=1u<<k;return val;}
static uint32_t bits[5][2];
#include "seed_crossing.hpp"
template<class S> uint32_t feasible(const Box& b,uint32_t words) {
  const I bx=box_interval(b,0),by=box_interval(b,1);
  bad=false;free_height=false;
  delta0=bx-C((bx.l+bx.u)/2);delta1=by-C((by.l+by.u)/2);delta2=C(0);
  auto x=seed<S>(bx,0),y=seed<S>(by,1);
  using P=V<S>;const S z=fixed<S>(0),one=fixed<S>(1),g=S(phi);
  P start={z,z,z},left={one,z,z},middle={S(C(1)-c108),S(s108),z};
  P right=start+g*(middle-left),end=left+g*(right-middle);
  P wing_l=unit_tip(start,left,x),wing_r=unit_tip(right,end,y,FOLD_Y_SIGN);
  P ray_l=left+half_turn(start-left,wing_l-left,middle-left),ray_r=right+half_turn(end-right,middle-right,wing_r-right);
  P outer_l=ray_l+g*(wing_l-left),inner_l=wing_l+g*(ray_l-left),outer_r=wing_r+g*(ray_r-right);
  if(bad) {bad=false;return words;}
  const SeedFaceCrossing<S> seed_face(start,left,middle,right,end);
  const P right_far=ray_r+g*(wing_r-right);
  if(seed_face.at(outer_l,{&wing_l,&inner_l}) || seed_face.at(inner_l,{&ray_l}) ||
     seed_face.at(right_far,{&wing_r,&outer_r}) || seed_face.at(outer_r,{&ray_r}))return 0;
  P vx[2],vy[2],vz[2],tail[2],last[2];
  auto X=lift(middle,ray_l,ray_r,vx,0);if(bad){bad=false;return words;}if(!X)return 0;
  uint32_t keep=0;
  for(int i=0;i<2;++i){
    auto base=words&bits[0][i];if(!base)continue;
    if(seed_face.at(vx[i],{&ray_l,&ray_r}))continue;
    auto Y=lift(ray_l,inner_l,vx[i],vy,1),Z=lift(ray_r,outer_r,vx[i],vz,2);
    if(bad){bad=false;keep|=base;continue;}if(!Y||!Z)continue;
    for(int j=0;j<2;++j)for(int k=0;k<2;++k){
      auto wb=base&bits[1][j]&bits[2][k];if(!wb)continue;
      auto F=norm(vy[j]-vz[k])-S(sq(phi));
      if(bad){bad=false;keep|=wb;continue;}if(missed(F,C(0)))continue;
      if(seed_face.at(vy[j],{&vx[i],&ray_l,&inner_l}) ||
         seed_face.at(vz[k],{&vx[i],&ray_r,&outer_r}))continue;
      P junction=vz[k]+g*(vy[j]-vx[i]),neighbor=vy[j]+g*(vz[k]-vx[i]);
      if(seed_face.at(junction,{&vy[j],&neighbor}) || seed_face.at(neighbor,{&vz[k]}))continue;
      auto T=lift(vy[j],inner_l,junction,tail,3);if(bad){bad=false;keep|=wb;continue;}if(!T)continue;
      for(int l=0;l<2;++l){
        auto wa=wb&bits[3][l];if(!wa)continue;
        P tip=junction+terminal_transfer(vy[j]-junction,tail[l]-junction,neighbor-junction);
        P rim=tip+g*(tail[l]-junction);
        const P terminal_other=tail[l]+g*(tip-junction);
        if(seed_face.at(tail[l],{&vy[j],&inner_l,&junction,&rim}) ||
           seed_face.at(tip,{&junction,&neighbor,&terminal_other}) ||
           seed_face.at(rim,{&terminal_other}))continue;
        auto U=lift(inner_l,outer_l,tail[l],last,4);
        if(bad){bad=false;keep|=wa;continue;}if(!U)continue;
        for(int m=0;m<2;++m){
          auto word=wa&bits[4][m];if(!word)continue;
          auto G=norm(last[m]-rim)-one;
          if(bad){bad=false;keep|=word;continue;}
          if(!missed(G,C(0)) && !seed_face.at(last[m],{&outer_l,&inner_l,&tail[l],&rim}) && !contract(F,G,b,i+2*j+4*k+8*l+16*m))keep|=word;
        }
      }
    }
  }
  return keep;
}
static void dump(ostream& f, const Box& b){f<<b.level<<' '<<b.x<<' '<<b.y<<' '<<b.masks<<'\n';}
int main(int argc,char** argv){
 if(argc!=5){cerr<<"usage: cover depth time-limit frontier.jsonl summary.json [previous-frontier]\n";return 2;}
 int max_depth=stoi(argv[1]); double seconds=stod(argv[2]);
 if(max_depth<1||max_depth>48||seconds<0)return 2;
 phi=(C(1)+rootI(C(5)))/C(2);s60=rootI(C(3))/C(2);c108=(C(1)-phi)/C(2);s108=rootI(C(1)-sq(c108));
 if(bad)return 3;
 for(int j=0;j<5;++j)for(int m=0;m<2;++m)bits[j][m]=group(j,m);
 deque<Box> todo; vector<Box> pending;
 todo.push_back({0,0,0,full});
 certificates.open(string(argv[4])+".roots");if(!certificates)return 6;
 auto begin=chrono::steady_clock::now();
 auto clock=[&]{return chrono::duration<double>(chrono::steady_clock::now()-begin).count();};
 uint64_t removed=0, split_count=0;int deepest=0;
 while(!todo.empty()){
   if(visits%64==0 && seconds>0 && clock()>=seconds)break;
   Box b=todo.front();todo.pop_front();++visits; deepest=max(deepest,b.level);
   uint32_t w=feasible<I>(b,b.masks);++fast_eval;
   if(w && b.level>=4){w=feasible<J>(b,w);++jet_eval;}
   if(w && b.level>=12){
      // Refine an auxiliary height without refining both seed axes.
      for(int j=0;j<3 && w;++j){
        split_step=j;uint32_t pass=0;
        for(part=0;part<Parts && pass!=w;++part){
            pass|=feasible<J>(b,w&~pass);++split_tests;
        }
        w=pass;
      }
      split_step=-1;
   }
   if(!w){++removed;continue;}
   b.masks=w;
   if(b.level>=max_depth){pending.push_back(b);continue;}
   ++split_count;
   for(int dx=0;dx<2;++dx)for(int dy=0;dy<2;++dy)todo.push_back({b.level+1,2*b.x+dx,2*b.y+dy,w});
 }
 pending.insert(pending.end(),todo.begin(),todo.end());
 ofstream f(argv[3]);if(!f)return 5;
 long double area=0;int lo=100,hi=-1;
 for(const auto& b:pending){dump(f,b);area+=ldexp(1.L,-2*b.level);lo=min(lo,b.level);hi=max(hi,b.level);}
 f.close();certificates.close();if(!f||!certificates)return 7;
 ofstream gfile(argv[4]);if(!gfile)return 6;
 if(1+3*split_count!=removed+pending.size())return 7;
 gfile<<setprecision(17)<<"{\"scope\":\"one signed contact chart; all square-sphere sheets\","
      <<"\"visited\":"<<visits<<",\"split\":"<<split_count<<",\"unvisited\":"<<todo.size()<<",\"interval_cells\":"<<fast_eval<<",\"centered_cells\":"<<jet_eval<<",\"lift_checks\":"<<root_eval
      <<",\"height_partitions\":"<<split_tests<<",\"newton_exclusions\":"<<newton_excluded<<",\"certified_sheet_boxes\":"<<cert_count<<",\"resolved_cells\":"<<removed<<",\"pending_cells\":"<<pending.size()<<",\"pending_area\":"<<double(area)
      <<",\"excluded_fraction_of_compact_square\":"<<double(1.L-area)<<",\"deepest\":"<<deepest<<",\"pending_levels\":["<<lo<<","<<hi<<"],\"wall_seconds\":"<<clock()<<",\"complete\":"<<(pending.empty()?"true":"false")<<"}\n";
 gfile.close();return gfile?0:7;
}
