// A placement and its relabeling must map back to each other. The incoming
// and outgoing tests therefore use the same pair of signed cells.
#include "overlap.cpp"
namespace rc {
using namespace ov;
static std::vector<int> leaf;
static std::vector<std::vector<int>> row_groups;
static std::vector<std::array<I,4>> values;
static std::array<I,4> shared(const Core& b, Ray h,Ray z,uint32_t mask,int level){
    I unknown={-INFINITY,INFINITY};
    std::array<I,4> v={distance(b.B6,b.B26).range,unknown,unknown,unknown};
    if(level==1 || !mask || h.state!=1 || z.state!=1)return v;
    // Image groups can share signs before a pivot becomes indeterminate.
    // Below such a pivot we use only the distances already determined.
    int w=__builtin_ctz(mask),end=31-__builtin_clz(mask);
    if(((w^end)&3) || (mask & ~(0x11111111u<<(w&3))))return v;
    P U=sum(b.E,signray(h,(w&1)?1:-1)),Q=sum(b.B19,signray(z,(w&2)?1:-1));
    Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
    if(r.state!=1 || (mask&~(0x01010101u<<(w&7))))return v;
    P R=sum(b.B6,signray(r,(w&4)?1:-1)),O=sum(R,times(A(ph),neg(Q,b.B6)));
    v[1]=n2(O).range; v[2]=distance(R,b.B25).range;
    Ray e=rays(neg(O,Q),neg(b.B26,Q),half,half);
    if(e.state!=1 || (mask & ~(w&16?0xffff0000u:0x0000ffffu)))return v;
    P S=sum(Q,signray(e,w&16?1:-1));v[3]=distance(b.E,S).range;return v;
}
struct Query{
    const uint32_t* rows;const Image& g;int index;uint32_t pending;
    int level;int64_t* diag;
    void visit(int j,const Target& target){
        for(int k:row_groups[j]){
            auto const& dest=source[k];
            if(!(dest.source & rows[5*j+4] & target.mask))continue;
            uint32_t bits=0;const uint32_t* r=rows+5*g.row;
            if(dest.free)bits=pending;
            else for(auto &q:dest.targets){
                if(q.chart==2*int(r[0])+int(r[1]) && q.x0<=int(r[2])&&int(r[2])<=q.x1&&q.y0<=int(r[3])&&int(r[3])<=q.y1)bits|=q.mask&pending;
            }
            if(!bits)continue;
            bool valid=true;
            for(int i=0;i<(level==2?4:level);i++)if(empty(cut(values[index][i],values[k][i]))){valid=false;break;}
            if(!valid){diag[0]++;continue;}
            pending&=~bits;if(!pending)return;
        }
    }
    void walk(int node,int size,int x,int y,const Target& t){
        if(!(tree[node].mask&t.mask)|| x>t.x1||y>t.y1||x+size<=t.x0||y+size<=t.y0)return;
        if(size==1){if(leaf[node]>=0)visit(leaf[node],t);return;}
        int s=size/2;
        for(int i=0;i<4&&pending;i++){int k=tree[node].child[i];if(k)walk(k,s,x+(i>>1)*s,y+(i&1)*s,t);}
    }
};
}
extern "C" void prep_reciprocal(const uint32_t* rows,int n,int level){
    using namespace rc;
    row_groups.clear();row_groups.resize(n);
    for(int k=0;k<int(source.size());k++)row_groups[source[k].row].push_back(k);
    values.clear();if(!level)return;
    values.resize(source.size());
    for(int i=0;i<n;i++){
        auto row=rows+5*i;
        Core b=first(independent(tc(row[2],depth),0),independent(tc(row[3],depth),1),row[0],row[1]);
        Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half),z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
        for(auto k:row_groups[i])values[k]=shared(b,h,z,source[k].source,level);
    }
}
extern "C" void reciprocal_rows(uint32_t* rows,int n,int level,int64_t* diag){
    using namespace rc;
    tree.clear();tree.resize(4);for(int i=0;i<n;i++)if(rows[5*i+4])insert(rows+5*i);
    leaf.assign(tree.size(),-1);
    for(int i=0;i<n;i++)if(rows[5*i+4]){
        const uint32_t* r=rows+5*i;int j=2*r[0]+r[1];
        for(int l=depth-1;l>=0;l--)j=tree[j].child[2*((r[2]>>l)&1)+((r[3]>>l)&1)];
        leaf[j]=i;
    }
    std::vector<uint32_t> keep(n);
    for(int k=0;k<int(source.size());k++){
        auto&g=source[k];uint32_t w=g.source&rows[5*g.row+4];if(!w)continue;
        if(g.free){keep[g.row]|=w;diag[1]+=__builtin_popcount(w);continue;}
        Query query{rows,g,k,w,level,diag};
        for(auto&t:g.targets){query.walk(t.chart,1<<depth,0,0,t);if(!query.pending)break;}
        keep[g.row]|=w&~query.pending;
    }
    for(int i=0;i<n;i++)rows[5*i+4]=keep[i];
}
