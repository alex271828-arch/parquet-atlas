#include "arms.cpp"
namespace joiner {
using namespace arm;
static std::vector<int32_t> table;
static int N=0;
extern "C" void prepare_transport(int n,const int32_t* p){N=n;table.assign(p,p+16*(N+1)*(N+1)*(N+1));}
static bool indices(I x,double base,double length,int &lo,int &hi){
    I z=(x-I(base))*I(N)/I(length);if(z.l>N||z.h<0)return false;
    lo=z.l<=0?0:std::min(N-1,int(std::ceil(z.l))-1);hi=z.h>=N?N-1:std::max(0,int(std::floor(z.h)));
    return lo<=hi;
}
static bool overlap(P M,P U,P R,P p4,P p7,P A2,P B6){
    I x[5][3];P rs[]={neg(U,M),neg(R,M),neg(p7,M),neg(p4,M),neg(A2,M)};
    A u=dp(rs[0],rs[2]),v=dp(rs[0],rs[3]);
    int i,Ii,j,Jj;if(!indices(u.range,-.5,1.5,i,Ii)||!indices(v.range,-.5,1.5,j,Jj))return false;
    A det[3]={dp(rs[0],cp(rs[2],rs[3])),dp(rs[0],cp(rs[2],rs[1])),dp(rs[0],cp(rs[3],rs[4]))};
    P e=neg(rs[1],rs[0]),mid=times(.5,sum(rs[0],rs[1])),r=neg(neg(B6,M),mid);
    P base=times(A(I(1)/root(I(3))),sum(rs[0],rs[1])),normal=times(A(I(2)/root(I(3))),cp(rs[1],rs[0]));
    A co=dp(r,base)/A(rt),si=dp(r,normal)/A(rt);
    int W=N+1;size_t cube=size_t(W)*W*W;
    for(int c=0;c<2;c++){
        I cos=cut(c?-co.range:co.range,I(0,1));if(empty(cos))continue;
        I t=si.range/(I(1)+cos);int k,Kk;if(!indices(t,-1,2,k,Kk))continue;
        for(int f=0;f<8;f++){
            bool valid=true;
            for(int bit=0;bit<3;bit++)if((f>>bit)&1?det[bit].range.l>0:det[bit].range.h<0)valid=false;
            if(!valid)continue;
            const auto* src=table.data()+(2*f+c)*cube;
            auto at=[&](int x,int y,int z){return src[(x*W+y)*W+z];};
            if(at(Ii+1,Jj+1,Kk+1)-at(i,Jj+1,Kk+1)-at(Ii+1,j,Kk+1)-at(Ii+1,Jj+1,k)
               +at(i,j,Kk+1)+at(i,Jj+1,k)+at(Ii+1,j,k)-at(i,j,k)>0)return true;
        }
    }
    return false;
}
static bool rings(const Core& b,P U,P R,P T,P m){
    Ray p=rays(neg(m,b.A2),neg(b.A8,b.A2),half,half),q=rays(neg(m,R),neg(T,R),half,half);
    if(p.state<0||q.state<0)return false;if(!p.state||!q.state)return true;
    for(int a:{-1,1})for(int c:{-1,1}){
        P v=sum(b.A2,signray(p,a)),w=sum(R,signray(q,c));
        if(nonzero((distance(v,w)-A(1)).range))continue;
        if(overlap(m,U,R,v,w,b.A2,b.B6))return true;
    }
    return false;
}
static uint32_t screen(I t,I v,int ct,int cv,uint32_t incoming){
    Core b=first(independent(t,0),independent(v,1),ct,cv);
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half),z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;if(!h.state||!z.state)return incoming;
    uint32_t kept=0;
    for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        uint32_t halfmask=incoming&(0x11111111u<<(i+2*j));if(!halfmask)continue;
        P U=sum(b.E,signray(h,i?1:-1)),Q=sum(b.B19,signray(z,j?1:-1));
        Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
        if(r.state<0)continue;if(!r.state){kept|=halfmask;continue;}
        for(int k=0;k<2;k++){
            uint32_t mask=halfmask&(0x01010101u<<(i+2*j+4*k));if(!mask)continue;
            P R=sum(b.B6,signray(r,k?1:-1)),T=sum(Q,times(A(ph),neg(R,b.B6)));
            Ray q1=rays(neg(b.A2,U),neg(R,U),half,half);if(q1.state<0)continue;if(!q1.state){kept|=mask;continue;}
            for(int s=0;s<2;s++){
                uint32_t ss=mask&(s?0xff00ff00u:0x00ff00ffu);
                if(ss&&rings(b,U,R,T,sum(U,signray(q1,s?1:-1))))kept|=ss;
            }
        }
    }
    return kept;
}
extern "C" void transport_rows(int n,int depth,uint32_t* rows){
    for(int i=0;i<n;i++){uint32_t* r=rows+5*i;r[4]=screen(tc(r[2],depth),tc(r[3],depth),r[0],r[1],r[4]);}
}
extern "C" int known_overlap(const double* q){
    P t[7];for(auto &v:t)for(auto& x:v){x=A(I(q[0],q[1]));q+=2;}return overlap(t[0],t[1],t[2],t[3],t[4],t[5],t[6]);
}
}
