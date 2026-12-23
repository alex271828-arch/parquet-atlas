// A body edge cannot cross the relative interior of a different panel.
#include "software/c50-closure-search/contact/arms.cpp"
#include <vector>
namespace embedding {
using namespace arm;
using Points = std::array<V,15>;
struct Panel { std::vector<int> vertices; std::vector<std::pair<int,int>> edges; };
static std::vector<Panel> panels[2];

static V bounds(P p){return {p[0].range,p[1].range,p[2].range};}
static int sign(I value){return value.l>0 ? 1 : value.h<0 ? -1 : 0;}

static bool crossing(const Points& points,int stage){
    for(const Panel& test:panels[stage]){
        const auto& face=test.vertices;
        V origin=points[face[0]];
        V normal=cross(minus(points[face[1]],origin),minus(points[face[2]],origin));
        std::array<int,15> side;side.fill(2);
        auto plane_side=[&](int v){
            if(side[v]==2)side[v]=sign(dot(normal,minus(points[v],origin)));
            return side[v];
        };
        for(auto [u,v]:test.edges){
            if(plane_side(u)*plane_side(v)!=-1)continue;
            V edge=minus(points[v],points[u]);
            int common=0;
            for(size_t i=0;i<face.size();++i){
                V a=minus(points[face[i]],points[u]),b=minus(points[face[(i+1)%face.size()]],points[u]);
                int s=sign(dot(edge,cross(a,b)));
                if(!s||(common&&common!=s)){common=0;break;}
                common=s;
            }
            if(common)return true;
        }
    }
    return false;
}

static uint32_t filter(I t,I v,int ct,int cv,uint32_t offered){
    Core b=first(independent(t,0),independent(v,1),ct,cv);
    Points x{};
    P core[10]={P{0,0,0},b.E,b.F,b.A2,b.A8,b.B19,neg(b.B26,times(A(ph),b.B19)),b.B26,b.B25,b.B6};
    for(int i=0;i<10;i++)x[i]=bounds(core[i]);
    if(crossing(x,0))return 0;
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    Ray z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    if(h.state<0||z.state<0)return 0;
    if(!h.state||!z.state)return offered;
    uint32_t keep=0;
    for(int ih=0;ih<2;ih++)for(int iz=0;iz<2;iz++){
        uint32_t m=offered&(0x11111111u<<(ih+2*iz));
        if(!m)continue;
        P u=sum(b.E,signray(h,ih?1:-1)),q=sum(b.B19,signray(z,iz?1:-1));
        Ray r=rays(neg(q,b.B6),neg(u,b.B6),be,half);
        if(r.state<0)continue;
        if(!r.state){keep|=m;continue;}
        x[10]=bounds(q);x[11]=bounds(u);
        for(int ir=0;ir<2;ir++){
            uint32_t w=m&(0x01010101u<<(ih+2*iz+4*ir));
            if(!w)continue;
            P placed=sum(b.B6,signray(r,ir?1:-1));
            x[12]=bounds(placed);
            x[13]=bounds(sum(placed,times(A(ph),neg(q,b.B6))));
            x[14]=bounds(sum(q,times(A(ph),neg(placed,b.B6))));
            if(!crossing(x,1))keep|=w;
        }
    }
    return keep;
}
}
extern "C" void embedding_begin(){for(auto& stage:embedding::panels)stage.clear();}
extern "C" void embedding_panel(int stage,const int* f,int n,const int* edges,int count){
    embedding::Panel p;p.vertices.assign(f,f+n);
    for(int i=0;i<count;i++)p.edges.emplace_back(edges[2*i],edges[2*i+1]);
    embedding::panels[stage].push_back(std::move(p));
}
extern "C" void embedding_rows(int count,int depth,uint32_t* rows){
    for(int i=0;i<count;i++,rows+=5)
        rows[4]=embedding::filter(tc(rows[2],depth),tc(rows[3],depth),rows[0],rows[1],rows[4]);
}
