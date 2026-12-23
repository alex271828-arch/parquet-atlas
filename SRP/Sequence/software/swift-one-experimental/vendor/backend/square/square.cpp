#include "arms.cpp"
namespace sqchart {
using namespace arm;
#include "proper.hpp"
static bool terminal=false;
struct Panel {P x,a,b,y;};
static Panel wing(P j,P u,P o,const AC& theta){
    P e=neg(u,j),f=neg(o,j),tangent=times(A(1)/A(st),neg(f,times(A(be),e)));
    P x=sum(times(A(.5),e),times(A(rt),sum(times(theta.c,tangent),times(theta.s,cp(e,tangent)))));
    A den=A(1)+dp(x,f);
    clip(den,{(one+half*be-rt*st).l,(one+half*be+rt*st).h});
    P y=neg(times(A(half+be)/den,sum(x,f)),e);
    return {sum(j,x),sum(j,sum(y,times(A(ph),x))),sum(j,sum(x,times(A(ph),y))),sum(j,y)};
}
static Ray hub(P origin,P a,P b){return rays(neg(a,origin),neg(b,origin),half,half);}
static P tip(P origin,const Ray& r,int s){return sum(origin,signray(r,s?1:-1));}
static bool bad(P a,P b){return nonzero((distance(a,b)-A(1)).range);}
static bool gram(P o,P a,P b,P c){
    P p=neg(a,o),q=neg(b,o),z=neg(c,o);A g=dp(p,q);
    if(!clip(g,{-.5,1}))return false;
    A S=dp(sum(p,q),z)-(A(1)+g)*n2(z),T=dp(cp(p,q),z);
    A G=(A(1)-g)*square(S)-A(2)*(A(1)+A(2)*g)*square(T);
    return !nonzero(G.range);
}
static bool square_angle(P origin,P l,P r){
    P a=neg(l,origin),b=neg(r,origin);
    return !nonzero(dp(a,b).range) && !nonzero((distance(l,r)-A(2)).range);
}
static uint64_t wordmask(int n,int category){
    uint64_t word=0;for(int i=category;i<64;i+=1<<n)word|=UINT64_C(1)<<i;return word;
}
#ifdef SRP_SQUARE_EXTENSION_HEADER
#include SRP_SQUARE_EXTENSION_HEADER
#endif
static bool circle_point(P axis,AC angle,P& point){
    int choice=0;A best=A(1)-square(axis[0]);
    for(int i=1;i<3;i++){A d=A(1)-square(axis[i]);if(d.range.l>best.range.l){choice=i;best=d;}}
    if(best.range.l<=0)return false;
    P e={0,0,0};e[choice]=1;
    P b=times(A(1)/sqrt_real(best),neg(e,times(axis[choice],axis)));
    point=sum(times(.5,axis),times(A(rt),sum(times(angle.c,b),times(angle.s,cp(axis,b)))));
    return true;
}
static uint64_t run(I t,I v,int tc,int vc,uint64_t mask,const AC* az=nullptr){
    P o={0,0,0},j={1,0,0},k={A(be),A(st),0};
    P u=sum(k,times(A(ph),j)),z=sum(j,times(A(ph),k));
    Panel L=wing(j,u,o,trig_a(independent(t,0),tc)),R=wing(k,z,o,trig_a(independent(v,1),vc));
    Points pts{};P base[]={o,j,u,z,k,L.x,L.a,L.b,L.y,R.x,R.a,R.b,R.y};
    for(int i=0;i<13;i++)pts[i]=box(base[i]);
    if(!fits(pts,0))return 0;
    Ray h=hub(o,L.y,R.y);if(h.state<0)return 0;if(!h.state && !az)return mask;
    P floating;
    if(az){
        if(!circle_point(neg(L.y,o),*az,floating))return mask;
        floating=sum(floating,o);
        if(bad(floating,R.y))return 0;
    }
    uint64_t keep=0;
    for(int ih=0;ih<2;ih++){
        uint64_t ww=mask&wordmask(1,ih);if(!ww)continue;
        P H=az?floating:tip(o,h,ih);
        if(az){
            I sig=dp(cp(neg(L.y,o),neg(R.y,o)),neg(H,o)).range;
            if(ih ? sig.h<0 : sig.l>0)continue;
        }
        Ray l=hub(L.y,L.b,H),r=hub(R.y,R.b,H);
        if(l.state<0||r.state<0)continue;
        if(!l.state||!r.state){keep|=ww;continue;}
        for(int il=0;il<2;il++)for(int ir=0;ir<2;ir++){
            int branch=ih+2*il+4*ir;
            uint64_t words=ww&wordmask(3,branch);if(!words)continue;
            P firstleft=tip(L.y,l,il),right=tip(R.y,r,ir);
            // A right angle at H is an additional linear placement condition.
            // Construct its left tip from the perpendicular unit ray and its
            // known unit bar to L.y. The pivot stays separated (D>=1/4).
            Ray alternate=rays(neg(right,H),neg(L.y,H),I(0),half);
            if(alternate.state<0)continue;
            for(int is=0;is<(alternate.state?2:1);is++){
            P left=alternate.state?tip(H,alternate,is):firstleft;
            bool valid=true;for(int i=0;i<3;i++)if(!clip(left[i],firstleft[i].range))valid=false;
            if(!valid||bad(left,L.b))continue;
            if(!square_angle(H,left,right))continue;
            P S=sum(left,neg(right,H));pts[13]=box(H);pts[14]=box(left);pts[15]=box(S);pts[16]=box(right);
            if(!fits(pts,1))continue;
            W fanH[5]={neg(L.y,H),neg(o,H),neg(R.y,H),neg(right,H),neg(left,H)};
            if(star_crosses(fanH))continue;
            Ray ll=hub(left,L.b,S),rr=hub(right,R.b,S);
            if(ll.state<0||rr.state<0)continue;
            if(!ll.state||!rr.state){keep|=words;continue;}
            for(int a=0;a<2;a++)for(int b=0;b<2;b++){
                int part=branch+8*a+16*b;uint64_t m=words&wordmask(5,part);if(!m)continue;
                P p=tip(left,ll,a),q=tip(right,rr,b);
                Ray cap=hub(S,p,q);if(cap.state<0)continue;
                if(!cap.state){keep|=m;continue;}
                for(int c=0;c<2;c++){
                    int word=part+32*c;uint64_t bit=UINT64_C(1)<<word;if(!(m&bit))continue;
                    P peak=tip(S,cap,c);
                    if(!gram(q,R.b,peak,R.a))continue;
                    pts[17]=box(p);pts[18]=box(q);pts[19]=box(peak);if(!fits(pts,2))continue;
#ifdef SRP_SQUARE_EXTENSION_HEADER
                    if(!extra_extension(base,H,left,right,S,p,q,peak,word))continue;
#endif
                    if(!terminal){keep|=bit;continue;}
                    Ray at_end=hub(q,R.b,peak);if(at_end.state<0)continue;
                    if(!at_end.state){keep|=bit;continue;}
                    for(int ie=0;ie<2;ie++){
                        P end=tip(q,at_end,ie);
                        if(bad(end,R.a))continue;
                        Ray at_pole=hub(end,R.a,peak);if(at_pole.state<0)continue;
                        if(!at_pole.state){keep|=bit;break;}
                        for(int ip=0;ip<2;ip++){
                            P pole=tip(end,at_pole,ip);
                            P a17=sum(pole,times(A(ph),neg(p,peak))),a10=sum(p,times(A(ph),neg(pole,peak)));
                            pts[20]=box(end);pts[21]=box(pole);pts[22]=box(a17);pts[23]=box(a10);
                            if(fits(pts,3)){keep|=bit;break;}
                        }
                        if(keep&bit)break;
                    }
                }
            }
            }
        }
    }
    return keep;
}
}
extern "C" void square_run(uint64_t*rows,int count,int depth){
    for(int i=0;i<count;i++,rows+=5) rows[4]=sqchart::run(tc(rows[2],depth),tc(rows[3],depth),rows[0],rows[1],rows[4]);
}

extern "C" void start_model(int extra){
    sqchart::terminal=extra;for(auto& a:sqchart::crossings)a.clear();for(auto& v:sqchart::chords)v.clear();
}
extern "C" void register_cross(int stage,const int* face,int n,const int* edges,int k){
    sqchart::Crossing c;c.face.assign(face,face+n);for(int i=0;i<k;i++)c.edges.emplace_back(edges[2*i],edges[2*i+1]);sqchart::crossings[stage].push_back(std::move(c));
}
extern "C" void register_chord(int stage,int a,int b,int type){
    I d=type==1?I(1):type==2?I(2):sq(arm::ph);sqchart::chords[stage].push_back({a,b,d});
}

extern "C" uint64_t square_circle(double t0,double t1,double v0,double v1,int ch,int cv,int d,int i,int az,uint64_t mask){
    AC a=trig_a(A(tc(i,d)),az);
    return sqchart::run({t0,t1},{v0,v1},ch,cv,mask,&a);
}
