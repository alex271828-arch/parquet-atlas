// Alternate conditions on the same two angular variables. The driver verifies
// the extra panel and its two support bars in the input before using this file.
#include "arms.cpp"
namespace arm {
static bool mobile(P p,P r,P a8,P f13){
    P E=neg(r,p),L=neg(a8,p),T=neg(f13,r);
    I c=(ph-I(1))/I(2),s=root(I(1)-sq(c));
    A u=dp(L,E),v=dp(T,E),l2=n2(L),r2=n2(T);
    // At a root the three named segments are unit. Keeping these conditional
    // equalities in the enclosures greatly reduces cancellation.
    if(!clip(l2,{1,1}) || !clip(r2,{1,1}))return false;
    A a=l2-square(u),b=dp(L,T)-u*v,d=r2-square(v);
    A k=(l2+A(I(2)*c)*u)/A(I(2)*s),h=(r2-A(I(2)*c)*v)/A(I(2)*s);
    A minor=a*d-square(b);
    if((a-square(k)).range.h<0||(d-square(h)).range.h<0||minor.range.h<0)return false;
    return !nonzero((minor-d*square(k)+A(2)*b*k*h-a*square(h)).range);
}
static bool near_end(const Core& b,P R,P T,P m,bool proper_check,P U){
    Ray p=rays(neg(m,b.A2),neg(b.A8,b.A2),half,half);
    Ray q=rays(neg(m,R),neg(T,R),half,half);
    if(p.state<0||q.state<0)return false;
    if(!p.state||!q.state)return true;
    for(int i:{-1,1})for(int j:{-1,1}){
        P z=sum(b.A2,signray(p,i)),w=sum(R,signray(q,j));
        if(nonzero((distance(z,w)-A(1)).range) || nonzero((dp(neg(z,m),neg(w,m))-A(.5)).range))continue;
        if(!mobile(z,w,b.A8,T))continue;
        if(proper_check){
            W f[5]={neg(U,m),neg(b.A2,m),neg(z,m),neg(w,m),neg(R,m)};
            if(star_crosses(f))continue;
        }
        return true;
    }
    return false;
}
static uint32_t extended(I xt,I yv,int ct,int cv,uint32_t old,bool other,bool proper_check){
    Core b=first(independent(xt,0),independent(yv,1),ct,cv);
    I old_cos=(A(I(2)/I(3))*distance(b.A2,b.B6)-A(1)).range;
    if(gridn && !foreign_open(old_cos,any))return 0;
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;
    if(!h.state||!z.state)return old;
    uint32_t keep=0;
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        P U=sum(b.E,signray(h,ih?1:-1)),Z=sum(b.B19,signray(z,iz?1:-1));
        if(gridn){
            I orth=(distance(U,b.A8)-A(2)+A(be)).range/(root(I(3))*st);
            if(!foreign_open(old_cos,orth))continue;
        }
        Ray r=rays(neg(Z,b.B6),neg(U,b.B6),be,half);
        if(r.state<0)continue;
        for(int ir=0;ir<2;ir++){
            int k=ih+2*iz+4*ir;uint32_t mask=old&(0x01010101u<<k);
            if(!mask)continue;
            if(!r.state){keep|=mask;continue;}
            P R=sum(b.B6,signray(r,ir?1:-1));
            P O=sum(R,times(A(ph),neg(Z,b.B6))),T=sum(Z,times(A(ph),neg(R,b.B6)));
            Ray q1=rays(neg(b.A2,U),neg(R,U),half,half);
            if(q1.state<0)continue;
            bool l[2]={true,true},hOK[2]={true,true};
            for(int s=0;s<2;s++)if(q1.state){
                P m=sum(U,signray(q1,s?1:-1));
                if(proper_check){
                    W links[5]={neg(m,U),neg(b.A2,U),neg(b.E,U),neg(b.B6,U),neg(R,U)};
                    if(star_crosses(links)){l[s]=false;continue;}
                }
                l[s]=near_end(b,R,T,m,proper_check,U);
            }
            if(other&&(l[0]||l[1])){
                Ray q20=rays(neg(O,Z),neg(b.B26,Z),half,half);
                if(q20.state<0)continue;
                for(int s=0;s<2;s++)if(q20.state)hOK[s]=right(b,R,Z,O,T,sum(Z,signray(q20,s?1:-1)));
            }
            for(int m=0;m<2;m++)for(int n=0;n<2;n++)if(l[m]&&hOK[n])keep|=mask&(1u<<(k+8*m+16*n));
        }
    }
    return keep;
}
}
extern "C" void extra_rows(int n,int depth,int mode,uint32_t *rows){
    for(int i=0;i<n;i++){uint32_t* p=rows+5*i;p[4]=arm::extended(tc(p[2],depth),tc(p[3],depth),p[0],p[1],p[4],mode&1,mode&2);}
}
