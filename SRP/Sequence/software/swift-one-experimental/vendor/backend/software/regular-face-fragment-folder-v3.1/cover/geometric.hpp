#include "interval_kernel.hpp"
#include "jet_kernel.hpp"
#include "affine.hpp"
#include "quadratic.hpp"
#include <deque>
#include <initializer_list>
#include <utility>
#include <stdexcept>
#include <sstream>
#include <map>
using Word=uint64_t;

template<class S> struct Vec { S x,y,z; };
template<class S> Vec<S> operator+(Vec<S> a,Vec<S> b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
template<class S> Vec<S> operator-(Vec<S> a,Vec<S> b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
template<class S> Vec<S> operator*(S s,Vec<S> a){return {s*a.x,s*a.y,s*a.z};}
template<class S> S dot(Vec<S>a,Vec<S>b){return a.x*b.x+a.y*b.y+a.z*b.z;}
template<class S> S norm(Vec<S>a){return sq(a.x)+sq(a.y)+sq(a.z);}
template<class S> Vec<S> cross(Vec<S>a,Vec<S>b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
template<class S> I value(S a){return I{a.l,a.u};}
template<class S> S range(I i){return S(i.l,i.u);}
template<> I range<I>(I i){return i;}
template<class S> S one(){return S(C(1));}
template<class S> S normsq(Vec<S>a, I known){return known.l>0?S(known):norm(a);}
template<class S> S physical(S a,I bound){
 if(!finite(a))return range<S>(bound);
 if constexpr(!is_same_v<S,I>){if(a.smooth)return a;}
 if(bound.l<=a.l && a.u<=bound.u)return a;
 double lo=max(a.l,bound.l),hi=min(a.u,bound.u);
 if(lo>hi)return a;  // Conservative if separate necessary constraints have inconsistent intervals.
 return range<S>(I{lo,hi});
}
template<class S> Vec<S> unit_or_bound(Vec<S> a,S n2){
 if(n2.l>0){bad=false;S inv=one<S>()/rootI(n2);return {physical(inv*a.x,{-1,1}),physical(inv*a.y,{-1,1}),physical(inv*a.z,{-1,1})};}
 S any=range<S>(I{-1,1});return {any,any,any};
}
template<class S> bool misses(S x,I r){return finite(x)&&(x.u<r.l||r.u<x.l);}
template<class S> bool collision(Vec<S>a,Vec<S>b){return false;}
template<class S> bool chord_miss(Vec<S>a, Vec<S>b,I L){return misses(norm(a-b),L);}

template<class S> struct Sphere{
 Vec<S> base,offset;S squared_height;
 bool possible=true;
};
// Distances supplied by the face list can replace a computed center distance
// on every genuine placement. Both heights and the tangent position survive.
template<class S> S strongest(S coords,S d){
 if(!finite(coords))return d;if(!finite(d))return coords;
 if constexpr(!is_same_v<S,I>){if(coords.smooth && !d.smooth)return coords;if(!coords.smooth && d.smooth)return d;}
 return coords.u-coords.l<=d.u-d.l?coords:d;
}
template<class S> Sphere<S> lift(Vec<S>A,Vec<S>B,Vec<S>Cp,
 S aa,S bb,S cc,I da,I db,I dc,bool equal_ab_ac,bool equal_db_dc,I limit0=I{-1,-1},I limit1=I{-1,-1}){
 Vec<S> e=B-A,f=Cp-A;
 Vec<S> n=cross(e,f);
 S n2, height2;
 Vec<S> tangent;
 if(equal_ab_ac && limit1.l>=0){
  if(cc.l>limit1.u||cc.u<limit0.l)return {{},{},cc,false};
  // Formula on the feasible domain. Keep nonsmooth status when clipping a
  // boundary, so a Taylor or interval Newton claim cannot cross a missing sheet.
  if(!finite(cc)||cc.l<limit0.l||cc.u>limit1.u)
    cc=range<S>(I{finite(cc)?max(cc.l,limit0.l):limit0.l,finite(cc)?min(cc.u,limit1.u):limit1.u});
  S plus2=S(C(4))*aa-cc;
  S sr=aa+S(da)-(S(db)+S(dc))*S(C(.5));
  S dr=S((dc-db)*C(.5));
  tangent=(sr/plus2)*(e+f);
  if(!equal_db_dc)tangent=tangent+(dr/cc)*(e-f);
  S hn=S(da)*(cc-S(limit0))*(S(limit1)-cc);
  bad=false;
  if(cc.l>0){
   S factor=(S(C(2))*rootI(hn))/(cc*plus2);
   height2=hn/(cc*plus2);return {A+tangent,factor*n,height2,true};
  }
  // In the equal-radii case the only dangling singularity is coincidence
  // of the two outer centers; a unit normal still has components in [-1,1].
  height2=S(da)*(S(limit1)-cc)/plus2;
  bad=false;
  Vec<S> offset=rootI(height2)*unit_or_bound(n,cc*plus2*S(C(.25)));
  return {A+tangent,offset,height2,true};
 }
 if(equal_ab_ac){
  // (e+f) and (e-f) are orthogonal. Their squared lengths are
  // 4l²-|B-C|² and |B-C|², respectively.
  S plus2=S(C(4))*aa-cc;
  S sr=S(aa+S(da)-(S(db)+S(dc))*S(C(.5)));
  // m+n=aa+da-(db+dc)/2; m-n=(dc-db)/2
  S onepart=sr/plus2;
  tangent=onepart*(e+f);
  height2=S(da)-onepart*sr;
  if(!equal_db_dc){
   S dr=S((dc-db)*C(.5)),twopart=dr/cc;
   tangent=tangent+twopart*(e-f);height2=height2-twopart*dr;
  }
  n2=S(C(.25))*cc*plus2;
 }else{
  S ab=(aa+bb-cc)*S(C(.5));n2=aa*bb-sq(ab);
  S m=(aa+S(da)-S(db))*S(C(.5)),k=(bb+S(da)-S(dc))*S(C(.5));
  S w=(bb*m-ab*k)/n2,z=(aa*k-ab*m)/n2;
  tangent=w*e+z*f;height2=S(da)-m*w-k*z;
 }
 if(finite(height2)&&height2.u<0)return {{},{},height2,false};
 Vec<S> dir=unit_or_bound(n,n2);
 // A restricted root still has a nonnegative physical height bounded by sqrt(da).
 height2=physical(height2,{0,da.u});bad=false;S height=rootI(height2);
 Vec<S> offset = height*dir;
 return {A+tangent,offset,height2,true};
}
template<class S> Vec<S> physical_point(Vec<S>P,Vec<S>A,I rad){
 double r=rootI(rad).u;
 auto clip=[&](S p,S a){if(!finite(a))return p;return physical(p,I{down(a.l-r),up(a.u+r)});};
 return {clip(P.x,A.x),clip(P.y,A.y),clip(P.z,A.z)};
}
// A strict crossing is proved using only interval inequalities. The edge
// has no endpoint on the face. Exact known face regularity is the premise.
template<class S,size_t NV> bool crosses_face(const Vec<S> (&p)[NV],const int* face,int m,
                                              initializer_list<pair<int,int>> edges){
 auto to=[](Vec<S>v){return Vec<I>{value(v.x),value(v.y),value(v.z)};};
 const auto O=to(p[face[0]]), N=cross(to(p[face[1]])-O,to(p[face[2]])-O);
 // One placement and one face per call. A shared endpoint has the same side
 // for every edge in this group; each new signed placement starts a fresh cache.
 array<I,NV> sides;
 array<bool,NV> known{};
 auto side=[&](int j){
  if(!known[j]){sides[j]=dot(N,to(p[j])-O);known[j]=true;}
  return sides[j];
 };
 for(auto edge:edges){
  const int a=edge.first,b=edge.second;
  I sa=side(a),sb=side(b);
  if(!(sa.l>0&&sb.u<0 || sb.l>0&&sa.u<0))continue;
  const auto origin=to(p[a]),direction=to(p[b])-origin;
  auto prev=to(p[face[m-1]])-origin;
  const bool above=sa.l>0;
  bool pierced=true,need_num=true;
  I den=sa-sb;Vec<I> num;
  for(int j=0;j<m;++j){
   auto next=to(p[face[j]])-origin;
   I turn=dot(cross(prev,next),direction);prev=next;
   // An interior piercing makes every turn strict, opposite the starting side.
   if(above ? turn.u<0 : turn.l>0)continue;
   if(above ? turn.l>=0 : turn.u<=0){pierced=false;break;}
   if(need_num){num=sa*(to(p[b])-O)-sb*(origin-O);need_num=false;}
   auto u=to(p[face[(j+m-1)%m]])-O,v=to(p[face[j]])-O;
   I q=dot(cross(v-u,num-den*u),N);
   if(above ? !(q.l>0) : !(q.u<0)){pierced=false;break;}
  }
  if(pierced)return true;
 }
 return false;
}
struct Cell{int chart,lev;uint64_t x,y;};
static int branch_horizon=12;
static chrono::steady_clock::time_point deadline;
static bool expired=false; static uint64_t branches=0;
template<class S> bool interior(Vec<S> P,Vec<S> A,Vec<S> B,Vec<S> D,Vec<S> E){
 auto ci=[&](Vec<S> a){return Vec<I>{value(a.x),value(a.y),value(a.z)};};
 auto a=ci(A)-ci(P),b=ci(B)-ci(P),c=ci(D)-ci(P),d=ci(E)-ci(P);
 I p=dot(b,cross(c,d)),q=-dot(a,cross(c,d)),r=dot(a,cross(b,d)),s=-dot(a,cross(b,c));
 return (p.l>0&&q.l>0&&r.l>0&&s.l>0)||(p.u<0&&q.u<0&&r.u<0&&s.u<0);
}

// Intersect two necessary enclosures, without supposing their derivatives agree
// away from the metric locus. A disjoint pair is an immediate contradiction.
template<class S> bool meet(S &a,S b){
 if(!finite(b))return true;
 if(!finite(a)){a=b;return true;}
 if(a.u<b.l||b.u<a.l)return false;
 // A Taylor form bounds the value on every possible realization. Narrowing
 // its scalar range does not invalidate that form. This does not supply a
 // derivative on the whole cell and is never used for J uniqueness tests.
 if constexpr(is_same_v<S,T>){
   I narrowed={max(a.l,b.l),min(a.u,b.u)};
   if(!a.smooth && b.smooth)a=b;
   a.l=narrowed.l;a.u=narrowed.u;return true;
 }
 if(a.l<b.l||b.u<a.u)a=range<S>(I{max(a.l,b.l),min(a.u,b.u)});
 return true;
}
template<class S> S pospart(S a){return !finite(a)?range<S>(I{0,INF}):physical(a,I{0,max(0.,a.u)});}
template<class S> struct DistanceLift {
 S aa,bb,ab,n2,m,n,r,s,h2; bool symmetric,balanced;
 // r,s in symmetric case are sum/difference coefficients, otherwise E,F coefficients.
 DistanceLift(S a2,S b2,S c2,I da,I db,I dc,bool symmetric,bool balanced):
   aa(a2),bb(b2),symmetric(symmetric),balanced(balanced){
   ab=(aa+bb-c2)*S(C(.5));m=(aa+S(da)-S(db))*S(C(.5));n=(bb+S(da)-S(dc))*S(C(.5));
   if(symmetric){
     S plus2=S(C(4))*aa-c2;
     S plus=aa+S(da)-(S(db)+S(dc))*S(C(.5));S minus=S((dc-db)*C(.5));
     r=plus/plus2;s=balanced?S(C(0)):minus/c2;
     h2=S(da)-r*plus-s*minus;n2=c2*plus2*S(C(.25));
   }else{
     n2=aa*bb-sq(ab);r=(bb*m-ab*n)/n2;s=(aa*n-ab*m)/n2;
     h2=S(da)-m*r-n*s;
   }
 }
 bool extension(S aq,S bq,S cq,I da,S normaldot,int sign,S &d){
   S u=(aa+aq-bq)*S(C(.5)),v=(bb+aq-cq)*S(C(.5)),base;
   S qh;
   if(symmetric){
     S t1=u+v,t2=u-v,plus2=S(C(2))*(aa+ab),minus2=S(C(2))*(aa-ab);
     qh=aq-sq(t1)/plus2-sq(t2)/minus2;
     base=S(da)+aq-S(C(2))*(r*t1+s*t2);
   }else{
     qh=aq-(bb*sq(u)-S(C(2))*ab*u*v+aa*sq(v))/n2;
     base=S(da)+aq-S(C(2))*(r*u+s*v);
   }
   if(finite(qh)&&qh.u<0)return false;
   bad=false;
   S mag=S(C(2))*rootI(pospart(h2)*pospart(qh));
   if(!finite(mag)||!finite(base))return true;
   if(finite(n2) && n2.l>0){
    // The normal displacement of the lifted point contributes its signed
    // volume against the other point, even if the latter's side is unresolved.
    bool previous_bad=bad; bad=false;
    I offset=C(2)*rootI(value(h2)/value(n2))*value(normaldot);
    I signed_distance=sign?value(base)+offset:value(base)-offset;
    bad=previous_bad;
    if(!meet(d,range<S>(signed_distance)))return false;
   }
   S a=base-mag,b=base+mag;
   bool positive=sign==0?normaldot.l>0:normaldot.u<0;
   bool negative=sign==0?normaldot.u<0:normaldot.l>0;
   if(positive)return meet(d,a);
   if(negative)return meet(d,b);
   // Unknown side, including a flat anchor. Keep either possibility but
   // retain their common hull for subsequent quantities.
   S first=d,second=d;bool one=meet(first,a),two=meet(second,b);
   if(!one&&!two)return false;
   if(!one){d=second;return true;}if(!two){d=first;return true;}
   return meet(d,range<S>(I{min(first.l,second.l),max(first.u,second.u)}));
 }
};

template<class S> bool sectors_cross(Vec<S>P,Vec<S> A,Vec<S>B,Vec<S>D,Vec<S>E){
 auto ci=[](Vec<S>a){return Vec<I>{value(a.x),value(a.y),value(a.z)};};
 auto a=ci(A)-ci(P),b=ci(B)-ci(P),c=ci(D)-ci(P),d=ci(E)-ci(P);
 I p=dot(b,cross(c,d)),q=-dot(a,cross(c,d)),r=dot(a,cross(b,d)),s=-dot(a,cross(b,c));
 return (p.l>0&&q.l>0&&r.u<0&&s.u<0)||(p.u<0&&q.u<0&&r.l>0&&s.l>0);
}
