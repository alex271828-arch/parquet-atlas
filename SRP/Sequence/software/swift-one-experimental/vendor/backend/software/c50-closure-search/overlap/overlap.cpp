#include "../contact/arms.cpp"
#include <vector>
#include <array>

namespace ov {
using namespace arm;
struct Node {int32_t child[4]={};uint32_t mask=0;};
struct Target {int chart,x0,x1,y0,y1;uint32_t mask;};
struct Image {int row;uint32_t source; bool free=false;std::vector<Target> targets;};
static std::vector<Node> tree;
static std::vector<Image> source;
static int depth=0;
static uint32_t bit_choices(I s,int bit){
    uint32_t a=0;for(int i=0;i<32;i++)if((i>>bit&1)?s.h>=0:s.l<=0)a|=1u<<i;
    return a;
}
static I triple(P a,P b,P c){return dp(cp(a,b),c).range;}
static int range(I co,I si,int chart,int& l,int& h){
    I cc=cut(chart?-co:co,{0,1}); if(empty(cc))return 0;
    I t=unit(si/(I(1)+cc));if(empty(t))return 0;
    I bins=(t+I(1))*I(std::ldexp(1.,depth-1));
    l=std::max(0,(int)std::ceil(bins.l)-1);h=std::min((1<<depth)-1,(int)std::floor(bins.h));
    return l<=h;
}
static bool hit(int node,int size,int x,int y,const Target& q){
    if(node<0 || !(tree[node].mask&q.mask) || x>q.x1 || y>q.y1 || x+size<=q.x0 || y+size<=q.y0)return false;
    if((q.x0<=x&&x+size-1<=q.x1&&q.y0<=y&&y+size-1<=q.y1)||size==1)return true;
    int s=size/2;
    for(int i=0;i<4;i++){int next=tree[node].child[i];if(next && hit(next,s,x+(i>>1)*s,y+(i&1)*s,q))return true;}
    return false;
}
static void insert(const uint32_t* r){
    int j=2*r[0]+r[1];tree[j].mask|=r[4];
    for(int d=depth-1;d>=0;d--){
        int k=2*((r[2]>>d)&1)+((r[3]>>d)&1);
        int next=tree[j].child[k];if(!next){next=int(tree.size());tree[j].child[k]=next;tree.emplace_back();}
        j=next;tree[j].mask|=r[4];
    }
}
// Compute the directed coordinate image. Q=11, P=20, O=12, tip=13.
// The target frame uses E=20−12, F=21−12 and X=11−12.
static void project(Image& image,const Core& b,P Q,P O,P tip,P P20,int locksign){
    P E=neg(P20,O),X=neg(Q,O),f=neg(tip,O),B=neg(b.B26,O);
    A den=A(1)+dp(E,f);if(!clip(den,{(one+half*be-rt*st).l,(one+half*be+rt*st).h}))return;
    A k=A(half+be),q=k/den;
    P F=neg(times(q,sum(E,f)),X);
    I c1=cut(((square(k)/den-A(1)-A(half*be))/A(rt*st)).range,((dp(X,F)-A(half*be))/A(rt*st)).range);
    I s1=cut((q*dp(X,cp(E,f))/A(rt*st)).range,(dp(X,cp(E,F))/A(rt*st)).range);
    I c2=cut((A(1)-A(I(2)/I(3))*n2(B)).range,(A(1)-A(I(2)/I(3))*dp(B,sum(E,X))).range);
    I s2=(A(I(4)/I(3))*dp(B,cp(E,X))).range;
    if(empty(c1)||empty(s1)||empty(c2)||empty(s2))return;
    uint32_t mask=0xffffffff;
    // Target bit1 places 19 from 11 with rays to 26 and 6.
    // Target bit4 places 5 from 19 with rays to 10 and 6.
    if(locksign){
        mask=bit_choices(triple(neg(b.B26,Q),neg(b.B6,Q),neg(b.B19,Q)),1)
            &bit_choices(triple(times(-1,b.B19),neg(b.B6,b.B19),neg(b.E,b.B19)),4);
    }
    if(locksign>1){
        // A whole body has to admit 31 with bars to 26,20,25,27.
        Ray hub=rays(neg(P20,b.B26),neg(b.B25,b.B26),half,half);
        if(hub.state<0)return;
        if(hub.state==1){
            P p27=sum(O,sum(F,times(A(ph),E)));
            uint32_t candidate=0;
            for(int s:{-1,1}){
                P p31=sum(b.B26,signray(hub,s));
                if(nonzero((distance(p31,p27)-A(1)).range))continue;
                auto m0=bit_choices(triple(neg(p27,P20),neg(b.B26,P20),neg(p31,P20)),0);
                auto m2=bit_choices(triple(neg(b.B19,b.B26),neg(p31,b.B26),neg(b.B25,b.B26)),2);
                candidate|=m0&m2;
            }
            mask&=candidate;
        }
    }
    if(!mask)return;
    for(int a=0;a<2;a++)for(int c=0;c<2;c++){
        Target t{2*a+c,0,0,0,0,mask};
        if(range(c1,s1,a,t.x0,t.x1)&&range(c2,s2,c,t.y0,t.y1))image.targets.push_back(t);
    }
}
static void images(const uint32_t* row,int id,int locksign,std::vector<Image>& output){
    I t=tc(row[2],depth),v=tc(row[3],depth);
    Core b=first(independent(t,0),independent(v,1),row[0],row[1]);uint32_t old=row[4];
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return;
    if(!h.state||!z.state){output.push_back({id,old,true,{}});return;}
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        uint32_t partial=old & (0x11111111u<<(ih+2*iz));if(!partial)continue;
        P U=sum(b.E,signray(h,ih?1:-1)),Q=sum(b.B19,signray(z,iz?1:-1));
        Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
        if(r.state<0)continue;
        if(!r.state){output.push_back({id,partial,true,{}});continue;}
        for(int ir=0;ir<2;ir++){
            auto group=partial&(0x01010101u<<(ih+2*iz+4*ir));if(!group)continue;
            P R=sum(b.B6,signray(r,ir?1:-1));P O=sum(R,times(A(ph),neg(Q,b.B6))),tip=sum(Q,times(A(ph),neg(R,b.B6)));
            Ray e=rays(neg(O,Q),neg(b.B26,Q),half,half);
            if(e.state<0)continue;
            if(!e.state){output.push_back({id,group,true,{}});continue;}
            for(int ie=0;ie<2;ie++){
                uint32_t w=group&(ie?0xffff0000u:0x0000ffffu);if(!w)continue;
                Image im{id,w,false,{}};project(im,b,Q,O,tip,sum(Q,signray(e,ie?1:-1)),locksign);
                output.push_back(std::move(im));
            }
        }
    }
}
}
extern "C" void start_images(int d){ov::depth=d;ov::source.clear();}
extern "C" void append_images(const uint32_t* rows,int begin,int count,int locksign){
    for(int i=begin;i<begin+count;i++)ov::images(rows+5*i,i,locksign,ov::source);
}
extern "C" void propagate(uint32_t* rows,int n,int64_t* stats){
    using namespace ov;
    tree.clear();tree.resize(4);for(int j=0;j<n;j++)if(rows[5*j+4])insert(rows+5*j);
    std::vector<uint32_t> keep(n,0),projected(n,0);
    for(auto const& g:source){
        uint32_t w=rows[5*g.row+4]&g.source;if(!w)continue;
        if(g.free||!g.targets.empty())projected[g.row]|=w;
        if(g.free){keep[g.row]|=w;stats[0]+=__builtin_popcount(w);continue;}
        for(auto& q:g.targets)if(hit(q.chart,1<<depth,0,0,q)){keep[g.row]|=w;break;}
    }
    for(int j=0;j<n;j++){stats[4]+=__builtin_popcount(rows[5*j+4]^projected[j]);stats[1]+=__builtin_popcount(rows[5*j+4]^keep[j]);rows[5*j+4]=keep[j];}
    stats[2]=tree.size();stats[3]=source.size();
}
extern "C" int control_row(uint32_t* row,int d,int target_chart,int ix,int iy,uint32_t dstmask){
    using namespace ov;depth=d;source.clear();images(row,0,2,source);
    for(auto const& g:source){
        if(g.free)return 2;
        for(auto &t:g.targets)if(t.chart==target_chart && t.x0<=ix&&ix<=t.x1&&t.y0<=iy&&iy<=t.y1&&(t.mask&dstmask))return 1;
    }
    return 0;
}
