// Replace either first signed hub height by a coordinate; invert the bridge fold on a line and circle.
#include "../contact/extra.cpp"
namespace mixed {
using namespace arm;
static double excluded_halfwidth=0;
extern "C" void attach_square(double h){excluded_halfwidth=h;}
static const I wc=rt*st,k=half+be;
static const I zrange={(half*be-wc).l,(half*be+wc).h};
static const I Cmin=sq((I(-1.5)*be-wc)/I(2));
static const I Cmax=sq((I(-1.5)*be+wc)/I(2));
static const double minnorm=std::min(Cmin.l,Cmax.l);
struct Contact {P E,F,X,Y,A2,A8,D26,D25,mid,ort; A z,T,g,p;};
static Contact pose(A t,int chart){
    auto tr=trig_a(t,chart);
    P E={1,0,0},F={be,st,0},X={half,A(rt)*tr.c,A(rt)*tr.s};
    A z=A(half*be)+A(wc)*tr.c;clip(z,zrange);
    A T=-A(wc)*tr.s,p=A(k)/(A(1)+z),g=A(k)*p-A(1);clip(g,zrange);
    P Y=neg(times(p,sum(X,F)),E),D26=sum(Y,times(A(ph),X)),D25=sum(X,times(A(ph),Y));
    return {E,F,X,Y,sum(times(A(ph),E),F),sum(E,times(A(ph),F)),D26,D25,times(.5,sum(E,X)),cp(E,X),z,T,g,p};
}
static std::array<A,2> line(const Contact& p,int side){
    return {(side?p.g:p.z)*A(.5)-A(be),side?p.p*p.T:p.T};
}
static int inverse(const Contact& p,int side,A dotval,int sign,AC &v){
    auto coeff=line(p,side);A C=coeff[0],S=coeff[1],norm=square(C)+square(S);
    if(!clip(norm,I(minnorm,2)))return -1;
    A target=dotval-A(be)-C,disc=norm-square(target);
    if(disc.range.h<0)return -1;
    A b=A(sign)*sqrt_real(disc);
    v.c=(-C*target-S*b)/norm;v.s=(S*target-C*b)/norm;
    if(!clip(v.c,any)||!clip(v.s,any))return -1;
    return 1;
}
static int hub(P& out,P origin,P u,P v,A a,A signed_height){
    A D=A(1)+a,vnorm=sqrt_real(A(2)*(A(1)-a));
    if(D.range.l<=0||vnorm.range.l<=0)return 0;
    P y=sum(times(A(.5)/D,sum(u,v)),times(signed_height/(D*vnorm),cp(u,v)));
    for(auto &q:y)if(!clip(q,any))return -1;
    out=sum(origin,y);return 1;
}
static unsigned check(I xt,I yt,int chart,int side,unsigned mask,int mode,const AC* original_bridge=nullptr){
    bool pair=mode!=0;
    Contact p=pose(independent(xt,0),chart);
    A h=independent(yt,1)*A(root(I(3))),a=(square(h)-A(1))/A(2);
    if(!clip(a,{-.5,1}))return 0;
    unsigned kept=0;
    for(int branch=0;branch<2;branch++){
        const unsigned select=side?(branch?0xccccccccu:0x33333333u):(branch?0xaaaaaaaau:0x55555555u);
        if(!(mask&select))continue;
        AC V;if(inverse(p,side,a,branch?1:-1,V)<0)continue;
        if(original_bridge && (!clip(V.c,original_bridge->c.range)||!clip(V.s,original_bridge->s.range)))continue;
        Core b={p.E,p.F,p.A2,p.A8,sum(times(A(1)-V.c,p.mid),times(V.s,p.ort)),p.X,p.D26,p.D25};
        auto coeff=line(p,1-side);A other=A(be)+coeff[0]*(A(1)-V.c)+coeff[1]*V.s;
        if(!clip(other,{-.5,1}))continue;
        A rad=A(1)+A(2)*other;if(rad.range.h<0)continue;
        if(excluded_halfwidth>0 && std::max(-h.range.l,h.range.h)<=excluded_halfwidth){
            I floor=sq(I(excluded_halfwidth));
            if(!clip(rad,{floor.l,3}))continue;
        }
        I inner_cos=(A(I(2)/I(3))*distance(b.A2,b.B6)-A(1)).range;
        if(gridn&&!foreign_open(inner_cos,any))continue;
        for(int s=0;s<2;s++){
            int ih=side?s:branch,iz=side?branch:s,base=ih+2*iz;
            unsigned group=mask & (0x11111111u<<base);if(!group)continue;
            A otherHeight=A(s?1:-1)*sqrt_real(rad);
            P U,Q;int uh=hub(U,b.E,neg(b.A2,b.E),neg(b.B6,b.E),side?other:a,side?otherHeight:h);
            int qh=hub(Q,b.B19,neg(b.B6,b.B19),neg(b.B26,b.B19),side?a:other,side?h:otherHeight);
            if(uh<0||qh<0)continue;
            if(!uh||!qh){kept|=group;continue;}
            if(gridn){
                I second=(distance(U,b.A8)-A(2)+A(be)).range/(root(I(3))*st);
                if(!foreign_open(inner_cos,second))continue;
            }
            Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
            if(r.state<0)continue;
            if(!r.state){kept|=group;continue;}
            for(int ir=0;ir<2;ir++){
                int k=base+4*ir;unsigned ss=group & (0x01010101u<<k);if(!ss)continue;
                P R=sum(b.B6,signray(r,ir?1:-1)),O=sum(R,times(A(ph),neg(Q,b.B6))),F=sum(Q,times(A(ph),neg(R,b.B6)));
                Ray q1=rays(neg(b.A2,U),neg(R,U),half,half),q20=rays(neg(O,Q),neg(b.B26,Q),half,half);
                if(q1.state<0 || (pair&&q20.state<0))continue;
                bool l[2]={true,true},rr[2]={true,true};
                for(int j=0;j<2;j++){
                    if(q1.state==1){
                        P M=sum(U,signray(q1,j?1:-1));
                        l[j]=mode==2?near_end(b,R,F,M,true,U):left(b,U,R,F,M,1);
                        if(mode==2){
                            W links[5]={neg(M,U),neg(b.A2,U),neg(b.E,U),neg(b.B6,U),neg(R,U)};
                            if(star_crosses(links))l[j]=false;
                        }
                    }
                    if(pair&&q20.state==1)rr[j]=right(b,R,Q,O,F,sum(Q,signray(q20,j?1:-1)));
                }
                for(int j=0;j<2;j++)for(int b=0;b<2;b++)if(l[j]&&rr[b])kept|=ss&(1u<<(k+8*j+16*b));
            }
        }
    }
    return kept;
}
} // namespace mixed
extern "C" unsigned mixed_cell(double xl,double xh,double yl,double yh,int chart,int side,unsigned mask,int pair){
    return mixed::check(I(xl,xh),I(yl,yh),chart,side,mask,pair);
}
extern "C" void mixed_rows(int n,int d,int side,unsigned* r){
    for(int i=0;i<n;i++,r+=4)r[3]=mixed::check(tc(r[1],d),tc(r[2],d),r[0],side,r[3],1);
}
// Original torus to mixed coordinates: return all mixed heights and inverse
// signs compatible with one original rectangle. Other word signs are unchanged.
extern "C" void mixed_transfer(double xl,double xh,double vl,double vh,int ct,int cv,int side,double* result){
    using namespace mixed;
    Contact p=pose(independent(I(xl,xh),0),ct);auto v=trig_a(independent(I(vl,vh),1),cv);
    auto coef=line(p,side);A a=A(be)+coef[0]*(A(1)-v.c)+coef[1]*v.s;
    A height=sqrt_real((A(1)+A(2)*a)/A(3)),orient=-coef[0]*v.s-coef[1]*v.c;
    result[0]=height.range.l;result[1]=height.range.h;
    result[2]=orient.range.l;result[3]=orient.range.h;
    result[4]=a.range.l;result[5]=a.range.h;
}
extern "C" double line_bound(){return mixed::minnorm;}
