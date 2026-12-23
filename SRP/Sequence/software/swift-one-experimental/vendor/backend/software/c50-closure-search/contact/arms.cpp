// Both residuals act on a common face-verified contact torus.
#include "../../c50-pyramid-global/algebra/linear.cpp"
namespace arm {
using P=W;
struct Ray { P foot, normal; A h2; int state; };
static const I one=I(1),half=I(.5),ph=(I(1)+root(I(5)))/I(2);
static const I be=(one-ph)/I(2),rt=root(I(3))/I(2),st=root(one-sq(be));
static bool clip(A& x,I limit){ x.range=cut(x.range,limit);return !empty(x.range); }
static P sum(P a,P b){return addw(a,b);}
static P neg(P a,P b){return subw(a,b);}
static P times(A z,P p){return sw(z,p);}
static A dp(P a,P b){return dw(a,b);}
static A n2(P a){return nw(a);}
static P cp(P a,P b){return cw(a,b);}
// Even matching outward intervals can contain two different exact constants.
static P plane_foot(P u,P v,I b,I c,const A& g,const A& den){
    if(b.l==c.l && b.h==c.h){
        if(b.l==b.h)return times(A(b)/(A(1)+g),sum(u,v));
        return sum(times(A((b+c)/I(2))/(A(1)+g),sum(u,v)),
                   times(A((b-c)/I(2))/(A(1)-g),neg(u,v)));
    }
    return times(A(1)/den,sum(times(A(b)-A(c)*g,u),times(A(c)-A(b)*g,v)));
}
static Ray rays(P u,P v,I b,I c){
    A g=dp(u,v);
    // Both incident rays are unit. Each equivalent form is an independent
    // enclosure, including when a Gram entry is close to a circle endpoint.
    if(!clip(g,(A(1)-A(.5)*n2(neg(u,v))).range) ||
       !clip(g,(A(.5)*n2(sum(u,v))-A(1)).range))return {{},{},0,-1};
    I radius=root((one-sq(b))*(one-sq(c)));
    if(!clip(g,I((b*c-radius).l,(b*c+radius).h)))return {{},{},0,-1};
    A D=A(1)-square(g),disc=A((one-sq(b))*(one-sq(c)))-square(g-A(b*c));
    if(disc.range.h<0)return {{},{},0,-1};
    if(D.range.l<=0)return {{},{},0,0};
    P foot=plane_foot(u,v,b,c,g,D);
    return {foot,times(A(1)/D,cp(u,v)),disc,1};
}
static P signray(const Ray& r,int s){
    P y=sum(r.foot,times(A(s)*sqrt_real(r.h2),r.normal));
    for(auto& a:y)clip(a,any);
    return y;
}
static A distance(P p,P q){return n2(neg(p,q));}
struct Core { P E,F,A2,A8,B6,B19,B26,B25; };
static Core first(A t,A v,int ct,int cv){
    AC T=trig_a(t,ct),V=trig_a(v,cv);
    P E={1,0,0},F={be,st,0},X={.5,A(rt)*T.c,A(rt)*T.s};
    A den=A(1)+A(half*be)+A(rt*st)*T.c;
    clip(den,I((one+half*be-rt*st).l,(one+half*be+rt*st).h));
    A fac=A(half+be)/den;
    P Y=neg(times(fac,sum(X,F)),E),B26=sum(Y,times(A(ph),X)),B25=sum(X,times(A(ph),Y));
    P A2=sum(times(A(ph),E),F),A8=sum(E,times(A(ph),F));
    P mid=times(.5,sum(E,X)),B6=neg(times(A(1)-V.c,mid),times(V.s,cp(neg(X,E),mid)));
    return {E,F,A2,A8,B6,X,B26,B25};
}
// Resultant for a bar joining two points, each with a two-point trilateration.
// Its signed factors give the same zero-set on regular real sheets.
static bool left(const Core& B,P hub,P tri,P tip,P middle,int mode,A *certificate=nullptr,int choice=0){
    // 4 and 7 are both unit distance from 1; take their two lifts independently.
    Ray p=rays(neg(middle,B.A2),neg(B.A8,B.A2),half,half);
    Ray q=rays(neg(middle,tri),neg(tip,tri),half,half);
    if(p.state<0||q.state<0)return false;
    if(!p.state||!q.state)return true;
    P a=neg(sum(B.A2,p.foot),middle),b=neg(sum(tri,q.foot),middle);
    A aa=dp(a,b)-A(.5),bb=dp(p.normal,b),cc=dp(a,q.normal),dd=dp(p.normal,q.normal);
    if(certificate) {*certificate=aa+A((choice&1)?1:-1)*sqrt_real(p.h2)*bb
        +A((choice&2)?1:-1)*sqrt_real(q.h2)*cc
        +A(((choice&1)?1:-1)*((choice&2)?1:-1))*sqrt_real(p.h2)*sqrt_real(q.h2)*dd; return true;}
    if(mode==2){
        A L=square(aa)+p.h2*square(bb)-q.h2*(square(cc)+p.h2*square(dd));
        A M=A(2)*(aa*bb-q.h2*cc*dd);
        if(nonzero((square(L)-p.h2*square(M)).range))return false;
    }
    for(int l:{-1,1})for(int r:{-1,1}){
        P P4=sum(B.A2,signray(p,l)),P7=sum(tri,signray(q,r));
        // Both forms of the same terminal unit distance hold at a root.
        if(nonzero((distance(P4,P7)-A(1)).range))continue;
        if(nonzero((dp(neg(P4,middle),neg(P7,middle))-A(.5)).range))continue;
        return true;
    }
    return false;
}
// 31 is unit from four placed centers; intersecting all four spheres
// yields a denominator-free scalar equation, valid also for collinear pivots.
static bool right(const Core& B,P tri,P q11,P O12,P tip,P q20,A *certificate=nullptr){
    P H=neg(q20,O12),f=neg(tip,O12),e=neg(q11,O12);
    A denominator=A(1)+dp(H,f);
    I low=one+half*be-rt*st,high=one+half*be+rt*st;
    if(!clip(denominator,{low.l,high.h}))return false;
    P Y=neg(times(A(half+be)/denominator,sum(H,f)),e);
    P p27=sum(O12,sum(Y,times(A(ph),H)));
    P p=neg(q20,B.B26),q=neg(B.B25,B.B26),z=neg(p27,B.B26);
    A g=dp(p,q);if(!clip(g,{-.5,1}))return false;
    A S=dp(sum(p,q),z)-(A(1)+g)*n2(z),T=dp(cp(p,q),z);
    A F=(A(1)-g)*square(S)-A(2)*(A(1)+A(2)*g)*square(T);
    if(certificate)*certificate=F;
    return !nonzero(F.range);
}
static uint32_t check(I xt,I yv,int ct,int cv,uint32_t old,int mode){
    Core b=first(independent(xt,0),independent(yv,1),ct,cv);
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;
    if(!h.state||!z.state)return old;
    uint32_t keep=0;
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        P U=sum(b.E,signray(h,ih?1:-1)),Z=sum(b.B19,signray(z,iz?1:-1));
        Ray r=rays(neg(Z,b.B6),neg(U,b.B6),be,half);
        if(r.state<0)continue;
        for(int ir=0;ir<2;ir++){
            int k=ih+2*iz+4*ir;
            uint32_t mask=old & (0x01010101u<<k);
            if(!mask)continue;
            if(!r.state){keep|=mask;continue;}
            P R=sum(b.B6,signray(r,ir?1:-1));
            // 3,6,11,12,13 is a regular pentagon, hence 12=3+phi(11-6),
            // 13=11+phi(3-6). Both formulas also hold on flat dihedral folds.
            P O=sum(R,times(A(ph),neg(Z,b.B6))),F=sum(Z,times(A(ph),neg(R,b.B6)));
            Ray q1=rays(neg(b.A2,U),neg(R,U),half,half);
            Ray q20=rays(neg(O,Z),neg(b.B26,Z),half,half);
            if(q1.state<0 || (mode!=0&&q20.state<0))continue;
            bool l[2]={true,true},rr[2]={true,true};
            for(int s=0;s<2;s++){
                if(q1.state==1)l[s]=left(b,U,R,F,sum(U,signray(q1,s?1:-1)),mode);
                if(mode!=0&&q20.state==1)rr[s]=right(b,R,Z,O,F,sum(Z,signray(q20,s?1:-1)));
            }
            for(int m=0;m<2;m++)for(int n=0;n<2;n++)if(l[m]&&rr[n])
                keep|=mask&(1u<<(k+8*m+16*n));
        }
    }
    return keep;
}
}
extern "C" uint32_t apply_cell(double xl,double xh,double yl,double yh,int a,int b,uint32_t mask,int mode){
    return arm::check({xl,xh},{yl,yh},a,b,mask,mode);
}
extern "C" void apply_rows(int n,int depth,int mode,uint32_t *rows){
    for(int i=0;i<n;i++){
        uint32_t* p=rows+5*i;
        p[4]=arm::check(tc(p[2],depth),tc(p[3],depth),p[0],p[1],p[4],mode);
    }
}
