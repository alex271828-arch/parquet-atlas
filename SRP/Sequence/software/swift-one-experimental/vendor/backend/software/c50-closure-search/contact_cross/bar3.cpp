// The registered bars meet the SAME vertex of a regular pentagon.
#include "../contact/arms.cpp"
namespace crossed {
using namespace arm;

static bool support(P left,P right,P v8,P v13,P v21){
    P E=neg(right,left),L=neg(v8,left),T=neg(v13,right),H=neg(v21,right);
    // The three projected linear rows for n in E-perp must be consistent;
    // this scalar identity is necessary even when every 2-by-2 pivot vanishes.
    A two_c(I(-2)*be),j=A(1)-two_c*dp(T,E),k=A(1)+two_c*dp(L,E);
    A h=n2(H)-two_c*dp(H,E);
    A det= k*dp(cp(E,T),H)-j*dp(cp(E,L),H)+h*dp(cp(E,L),T);
    if(nonzero(det.range))return false;

    // 16-left has dot cos(108) with E and 1/2 with L. Subtracting
    // the two regular-pentagon tip formulas gives 14=16+phi*E.
    Ray ray16=rays(E,L,be,half);
    if(ray16.state<0)return false;
    if(ray16.state){
        bool possible=false;
        for(int sign:{-1,1}){
            P v=neg(signray(ray16,sign),times(A(I(2)*be),E)); // 14-right
            if(nonzero((dp(v,T)-A(.5)).range))continue;
            if(nonzero((A(2)*dp(v,H)-n2(H)).range))continue;
            if(nonzero((n2(neg(v,H))-A(1)).range))continue;
            possible=true;break;
        }
        if(!possible)return false;
    }

    // Independent pivot for the same 14: triangles at 13 prescribe two
    // 60-degree angles. A vanishing cross product can carry a free fiber.
    P t=neg(right,v13),h21=neg(v21,v13);
    Ray ray14=rays(t,h21,half,half);
    if(ray14.state<=0)return ray14.state==0;
    for(int sign:{-1,1}){
        P v=neg(signray(ray14,sign),t); // 14-right
        if(nonzero((dp(v,E)+A(be)).range))continue;
        P v16=sum(v,times(A(I(2)*be),E)); // 16-left
        if(nonzero((dp(v16,L)-A(.5)).range))continue;
        return true;
    }
    return false;
}

static bool far_tip(P Q,P O,P T,P W,P& P21){
    P h=neg(W,O),f=neg(T,O),e=neg(Q,O);
    A den=A(1)+dp(h,f);
    I lo=one+half*be-rt*st,hi=one+half*be+rt*st;
    if(!clip(den,{lo.l,hi.h}))return false;
    P21=sum(O,neg(times(A(half+be)/den,sum(h,f)),e));
    return true;
}

static uint32_t filter(I t,I v,int ct,int cv,uint32_t offered){
    Core b=first(independent(t,0),independent(v,1),ct,cv);
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;
    if(!h.state||!z.state)return offered;
    uint32_t keep=0;
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        uint32_t halfmask=offered&(0x11111111u<<(ih+2*iz));if(!halfmask)continue;
        P U=sum(b.E,signray(h,ih?1:-1)),Q=sum(b.B19,signray(z,iz?1:-1));
        Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
        if(r.state<0)continue;if(!r.state){keep|=halfmask;continue;}
        for(int ir=0;ir<2;ir++){
            int k=ih+2*iz+4*ir;uint32_t subset=halfmask&(0x01010101u<<k);if(!subset)continue;
            P R=sum(b.B6,signray(r,ir?1:-1)),O=sum(R,times(A(ph),neg(Q,b.B6))),T=sum(Q,times(A(ph),neg(R,b.B6)));
            Ray m=rays(neg(b.A2,U),neg(R,U),half,half),w=rays(neg(O,Q),neg(b.B26,Q),half,half);
            if(m.state<0||w.state<0)continue;
            if(!m.state||!w.state){keep|=subset;continue;}
            P far[2];bool ok[2];
            for(int j=0;j<2;j++)ok[j]=far_tip(Q,O,T,sum(Q,signray(w,j?1:-1)),far[j]);
            for(int i=0;i<2;i++){
                uint32_t mask=subset&(i?0xff00ff00u:0x00ff00ffu);if(!mask)continue;
                P M=sum(U,signray(m,i?1:-1));
                Ray a=rays(neg(M,b.A2),neg(b.A8,b.A2),half,half),c=rays(neg(M,R),neg(T,R),half,half);
                if(a.state<0||c.state<0)continue;
                if(!a.state||!c.state){keep|=mask;continue;}
                for(int l:{-1,1})for(int q:{-1,1}){
                    P left=sum(b.A2,signray(a,l)),right=sum(R,signray(c,q));
                    if(nonzero((distance(left,right)-A(1)).range)||nonzero((dp(neg(left,M),neg(right,M))-A(.5)).range))continue;
                    for(int j=0;j<2;j++){
                        uint32_t bit=mask&(1u<<(k+8*i+16*j));
                        if(bit&&!(bit&keep)&&ok[j]&&support(left,right,b.A8,T,far[j]))keep|=bit;
                    }
                }
            }
        }
    }
    return keep;
}
}
extern "C" void cross_rows(int n,int d,uint32_t* rows){
    for(int i=0;i<n;++i){
        uint32_t* r=rows+5*i;
        r[4]=crossed::filter(tc(r[2],d),tc(r[3],d),r[0],r[1],r[4]);
    }
}
extern "C" int cross_control(const double* q){
    arm::P t[5];for(auto& v:t)for(auto& x:v){x=A(I(q[0],q[1]));q+=2;}
    return crossed::support(t[0],t[1],t[2],t[3],t[4]);
}
