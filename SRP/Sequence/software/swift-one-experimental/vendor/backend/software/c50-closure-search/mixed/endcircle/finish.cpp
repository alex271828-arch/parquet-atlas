// The face recognizer supplies the roles. Numbers in variable names are their
// labels in the C50 example. Every disc interval includes the tangent endpoint.
#include "../../contact/arms.cpp"
namespace finish {
using namespace arm;
static bool inconsistent(P a,P b){return nonzero((distance(a,b)-A(1)).range);}

// The true unit neighbors of endpoints u,v of a unit edge form one circle.
static bool neighbor_circle(P u,P v,AC angle,P& point){
    P axis=neg(v,u);int best=0;A spread=A(1)-square(axis[0]);
    for(int j=1;j<3;j++){
        A cand=A(1)-square(axis[j]);
        if(cand.range.l>spread.range.l){spread=cand;best=j;}
    }
    if(spread.range.l<=0)return false;
    P ref={0,0,0};ref[best]=1;
    P across=times(A(1)/sqrt_real(spread),neg(ref,times(axis[best],axis)));
    point=sum(u,sum(times(A(.5),axis),times(A(rt),
          sum(times(angle.c,across),times(angle.s,cp(axis,across))))));
    return true;
}
static bool possible_neighbor(P v14,P v15,P v21,P v28){
    P a=neg(v15,v14),b=neg(v21,v14),w=neg(v28,v14);
    A g=dp(a,b);if(!clip(g,{-.5,1}))return false;
    A s=dp(sum(a,b),w)-(A(1)+g)*n2(w),t=dp(cp(a,b),w);
    return !nonzero(((A(1)-g)*square(s)-A(2)*(A(1)+A(2)*g)*square(t)).range);
}
static bool far_panel(P v11,P v12,P v13,P v20,P& v21,P& v28){
    P h=neg(v20,v12),f=neg(v13,v12),e=neg(v11,v12);
    A den=A(1)+dp(h,f);
    if(!clip(den,{(one+half*be-rt*st).l,(one+half*be+rt*st).h}))return false;
    P y=neg(times(A(half+be)/den,sum(h,f)),e);
    v21=sum(v12,y);v28=sum(v20,times(A(ph),y));return true;
}
static bool closes(P v4,P v7,P v8,P v13,P v21,P v28){
    P edge=neg(v7,v4);
    Ray p=rays(edge,neg(v8,v4),be,half);
    if(p.state<=0)return p.state==0;
    for(int sign:{-1,1}){
        P tip=signray(p,sign),v14=sum(v4,sum(tip,times(A(ph),edge)));
        if(inconsistent(v13,v14)||inconsistent(v21,v14))continue;
        P v15=sum(v7,times(A(ph),tip));
        if(possible_neighbor(v14,v15,v21,v28))return true;
    }
    return false;
}
static unsigned evaluate(I t,I v,int ct,int cv,I az,int caz,unsigned offered){
    Core b=first(independent(t,0),independent(v,1),ct,cv);AC turn=trig_a(A(az),caz);
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;if(!h.state||!z.state)return offered;
    unsigned keep=0;
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        unsigned hm=offered&(0x11111111u<<(ih+2*iz));if(!hm)continue;
        P v0=sum(b.E,signray(h,ih?1:-1)),v11=sum(b.B19,signray(z,iz?1:-1)),v1;
        if(!neighbor_circle(v0,b.A2,turn,v1)){keep|=hm;continue;}
        Ray r=rays(neg(v11,b.B6),neg(v0,b.B6),be,half);
        if(r.state<0)continue;if(!r.state){keep|=hm;continue;}
        for(int ir=0;ir<2;ir++){
            unsigned rm=hm&(0x01010101u<<(ih+2*iz+4*ir));if(!rm)continue;
            P v3=sum(b.B6,signray(r,ir?1:-1));
            if(inconsistent(v3,v1))continue;
            P v12=sum(v3,times(A(ph),neg(v11,b.B6)));
            P v13=sum(v11,times(A(ph),neg(v3,b.B6)));
            Ray w=rays(neg(v12,v11),neg(b.B26,v11),half,half);
            Ray l=rays(neg(v1,b.A2),neg(b.A8,b.A2),half,half);
            Ray rr=rays(neg(v1,v3),neg(v13,v3),half,half);
            if(w.state<0||l.state<0||rr.state<0)continue;
            if(!w.state||!l.state||!rr.state){keep|=rm;continue;}
            for(int j=0;j<2;j++){
                unsigned wm=rm&(j?0xffff0000u:0x0000ffffu);if(!wm)continue;
                P v20=sum(v11,signray(w,j?1:-1)),v21,v28;
                if(!far_panel(v11,v12,v13,v20,v21,v28))continue;
                for(int i:{-1,1})for(int k:{-1,1}){
                    P v4=sum(b.A2,signray(l,i)),v7=sum(v3,signray(rr,k));
                    if(inconsistent(v4,v7)||nonzero((dp(neg(v4,v1),neg(v7,v1))-A(.5)).range))continue;
                    if(closes(v4,v7,b.A8,v13,v21,v28))keep|=wm;
                }
            }
        }
    }
    return keep;
}
}
extern "C" unsigned finish_circle(double xl,double xh,double vl,double vh,int ct,int cv,int d,int i,int c,unsigned mask){
    return finish::evaluate({xl,xh},{vl,vh},ct,cv,tc(i,d),c,mask);
}
