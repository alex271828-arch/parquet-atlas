#include "../../contact_cross/cross.cpp"
namespace endcircle{
using namespace arm;
static bool unitgap(P a,P b){return nonzero((distance(a,b)-A(1)).range);}
static bool link_bad(P M,P U,P V,P X,P Y,P Z){
 W f[5]={neg(U,M),neg(V,M),neg(X,M),neg(Y,M),neg(Z,M)};return star_crosses(f);
}
static bool circle(P base,P tip,AC c,P& m){
 P e=neg(tip,base);int best=0;A g=A(1)-square(e[0]);
 for(int j=1;j<3;j++){A q=A(1)-square(e[j]);if(q.range.l>g.range.l){g=q;best=j;}}
 if(g.range.l<=0)return false;
 P axis={0,0,0};axis[best]=1;
 P f=times(A(1)/sqrt_real(g),neg(axis,times(e[best],e)));
 m=sum(base,sum(times(A(.5),e),times(A(rt),sum(times(c.c,f),times(c.s,cp(e,f))))));
 return true;
}
// u and v are the two prescribed unit rays. The pivot dot has a verified
// bound from both contact orientations of the whole-body angular frontier.
static Ray bounded(P u,P v,double gmax){
 A g=dp(u,v);if(!clip(g,{-.5,gmax}))return {{},{},0,-1};
 A D=A(1)-square(g),disc=A(.5625)-square(g-A(.25));
 if(disc.range.h<0)return {{},{},0,-1};
 if(D.range.l<=0)return {{},{},0,0};
 return {times(A(.5)/(A(1)+g),sum(u,v)),times(A(1)/D,cp(u,v)),disc,1};
}
static unsigned pass(I xt,I vt,int ct,int cv,I mt,int cm,unsigned mask,unsigned mode){
 Core b=first(independent(xt,0),independent(vt,1),ct,cv);
 Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half),z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
 if(h.state<0||z.state<0)return 0;if(!h.state||!z.state)return mask;unsigned keep=0;
 AC c=trig_a(A(mt),cm);
 for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
   unsigned hh=mask&(0x11111111u<<(ih+2*iz));if(!hh)continue;
   P U=sum(b.E,signray(h,ih?1:-1)),Q=sum(b.B19,signray(z,iz?1:-1)),M;
   if(!circle(U,b.A2,c,M)){keep|=hh;continue;}
   Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);if(r.state<0)continue;
   if(!r.state){keep|=hh;continue;}
   for(int ir=0;ir<2;ir++){
      unsigned ww=hh&(0x01010101u<<(ih+2*iz+4*ir));if(!ww)continue;
      P R=sum(b.B6,signray(r,ir?1:-1)),O=sum(R,times(A(ph),neg(Q,b.B6))),T=sum(Q,times(A(ph),neg(R,b.B6)));
      if(unitgap(R,M))continue;
      if(!(mode&4)&&link_bad(U,M,b.A2,b.E,b.B6,R))continue;
      Ray w=(mode&2)?bounded(neg(O,Q),neg(b.B26,Q),-0.27999):rays(neg(O,Q),neg(b.B26,Q),half,half);
      if(w.state<0)continue;
      Ray l=rays(neg(M,b.A2),neg(b.A8,b.A2),half,half),rr=rays(neg(M,R),neg(T,R),half,half);
      if(l.state<0||rr.state<0)continue;
      for(int f=0;f<2;f++){
        unsigned group=ww&(f?0xffff0000u:0x0000ffffu);if(!group)continue;P P21,P28;
        P W;
        if(w.state){W=sum(Q,signray(w,f?1:-1));if((!(mode&4)&&!right(b,R,Q,O,T,W))||!crossed::far_tip(Q,O,T,W,P21,P28))continue;}
        if(!l.state||!rr.state){keep|=group;continue;}
        for(int sl:{-1,1})for(int sr:{-1,1}){
           P p=sum(b.A2,signray(l,sl)),q=sum(R,signray(rr,sr));
           if(unitgap(p,q)||nonzero((dp(neg(p,M),neg(q,M))-A(.5)).range))continue;
           if(!(mode&4)&&link_bad(M,U,b.A2,p,q,R))continue;
           Ray panel=rays(neg(q,p),neg(b.A8,p),be,half);
           if(panel.state<0)continue;
           if(panel.state){
             bool ok=false;
             for(int sk:{-1,1}){P u=signray(panel,sk),v14=sum(p,sum(u,times(A(ph),neg(q,p))));
               if(unitgap(T,v14))continue;
               if((mode&4)&&w.state&&unitgap(P21,v14))continue;
               if((mode&8)&&w.state){
                    P v15=sum(q,times(A(ph),u));
                    if(mode&32){
                        P a=neg(v15,v14),bb=neg(P21,v14),w=neg(P28,v14);
                        A g=dp(a,bb);
                        if(!clip(g,{-.5,1}))continue;
                        A t=dp(sum(a,bb),w)-(A(1)+g)*n2(w),z=dp(cp(a,bb),w);
                        if(nonzero(((A(1)-g)*square(t)-A(2)*(A(1)+A(2)*g)*square(z)).range))continue;
                    }else if(!crossed::four_bars(v14,v15,P21,P28))continue;
                    if((mode&16)&&!crossed::four_bars(P21,v14,P28,v15))continue;
               }
               ok=true;}
             if(!ok)continue;
           }
           if(w.state&&(mode&1)&&!crossed::support(p,q,b.A8,T,P21,P28))continue;
           keep|=group;
        }
      }
   }
 }
 return keep;
}
}
extern "C" unsigned end_circle(double xl,double xh,double vl,double vh,int ct,int cv,int d,int i,int chart,unsigned mask,unsigned mode){
 return endcircle::pass({xl,xh},{vl,vh},ct,cv,tc(i,d),chart,mask,mode);
}
