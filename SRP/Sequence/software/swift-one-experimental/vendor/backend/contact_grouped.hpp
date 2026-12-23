// All projected inverse folds and the shared invariant are enclosed per
// occupied dyadic block. Failure even against these boxes excludes a word.
// Included after the exact opposite image and worker definitions.
namespace grouped {
using namespace ov;
struct Bound {
    int x0=INT32_MAX,x1=-1,y0=INT32_MAX,y1=-1;uint32_t mask=0;
    void add(const Target& t) {
        x0=std::min(x0,t.x0);x1=std::max(x1,t.x1);y0=std::min(y0,t.y0);y1=std::max(y1,t.y1);mask|=t.mask;
    }
    void add(const Bound& o){if(o.mask)add({0,o.x0,o.x1,o.y0,o.y1,o.mask});}
};
struct Bucket {int ch[4]={};uint32_t mask=0;I chord={INFINITY,-INFINITY};Bound reverse[4];};
static std::vector<Bucket> cells;static std::vector<I> chords;static int level=0;
static void widen(I& a,I b){a.l=std::min(a.l,b.l);a.h=std::max(a.h,b.h);}
// A block stores independent enclosures for the image, its return image,
// the possible signs, and the squared distance between the exchanged pair.
// A surviving leaf need not represent a unique or simultaneous placement.
// No exact mutually compatible pair can be removed by these enclosures.
static uint32_t match(int j,int sz,int x,int y,const Target& q,const uint32_t* r,I value,uint32_t pending){
    const Bucket& b=cells[j];
    if(!(b.mask&q.mask)||x>q.x1||y>q.y1||x+sz<=q.x0||y+sz<=q.y0||empty(cut(value,b.chord)))return 0;
    const Bound& inv=b.reverse[2*r[0]+r[1]];
    pending&=inv.mask;if(!pending || inv.x0>int(r[2])||inv.x1<int(r[2])||inv.y0>int(r[3])||inv.y1<int(r[3]))return 0;
    if(sz==1<<(depth-level))return pending;
    uint32_t found=0;int s=sz/2;
    for(int k=0;k<4 && found!=pending;k++)if(b.ch[k])
        found|=match(b.ch[k],s,x+(k>>1)*s,y+(k&1)*s,q,r,value,pending&~found);
    return found;
}
}
extern "C" void group_chords(uint32_t*rows,int n,int workers){
    using namespace grouped;chords.resize(n);
    workers=std::min(std::max(1,workers),std::max(n,1));std::vector<std::thread> pool;
    auto run=[&](int k){
        for(int j=n*k/workers;j<n*(k+1)/workers;j++){
            const uint32_t*r=rows+5*j;
            Core b=first(independent(tc(r[2],depth),0),independent(tc(r[3],depth),1),r[0],r[1]);
            chords[j]=distance(b.B6,b.B26).range;
        }
    };
    for(int k=1;k<workers;k++)pool.emplace_back(run,k);run(0);for(auto& th:pool)th.join();
}
extern "C" void group_step(uint32_t*rows,int n,int l,int workers){
    using namespace grouped;
    level=std::min(l,depth);cells.clear();cells.resize(4);std::vector<int> last(n,-1);
    for(int i=0;i<n;i++){
        auto r=rows+5*i;if(!r[4])continue;int j=2*r[0]+r[1];
        for(int d=depth-1;d>=depth-level;d--){
            int k=2*((r[2]>>d)&1)+((r[3]>>d)&1),next=cells[j].ch[k];
            if(!next){next=int(cells.size());cells[j].ch[k]=next;cells.emplace_back();}j=next;
        }last[i]=j;cells[j].mask|=r[4];widen(cells[j].chord,chords[i]);
    }
    const int limit=1<<depth;
    for(auto& g:source)if(last[g.row]>=0 && (rows[5*g.row+4]&g.source)){
        auto &leaf=cells[last[g.row]];
        if(g.free){for(int k=0;k<4;k++)leaf.reverse[k].add({k,0,limit-1,0,limit-1,0xffffffffu});}
        else for(auto &q:g.targets)leaf.reverse[q.chart].add(q);
    }
    for(int j=cells.size()-1;j>=0;j--)for(int k:cells[j].ch)if(k){
        auto &p=cells[j];auto &c=cells[k];p.mask|=c.mask;widen(p.chord,c.chord);
        for(int j=0;j<4;j++)p.reverse[j].add(c.reverse[j]);
    }
    std::vector<uint32_t> keep(n,0);workers=std::min(std::max(1,workers),std::max(1,n));
    std::vector<std::thread> pool;
    auto run=[&](int k){
        // make_images orders all groups by original row number. Splitting
        // here makes each output mask private to the thread that writes it.
        int begin=n*k/workers,end=n*(k+1)/workers;
        auto pos=std::lower_bound(source.begin(),source.end(),begin,[](const Image& g,int i){return g.row<i;});
        for(;pos!=source.end()&&pos->row<end;pos++){
            auto& g=*pos;auto row=rows+5*g.row;uint32_t w=g.source&row[4];
            if(!w)continue;
            if(g.free){keep[g.row]|=w;continue;}
            for(auto &q:g.targets){
                keep[g.row]|=match(q.chart,limit,0,0,q,row,chords[g.row],w&~keep[g.row]);
                if((keep[g.row]&w)==w)break;
            }
        }
    };
    for(int k=1;k<workers;k++)pool.emplace_back(run,k);run(0);for(auto &th:pool)th.join();
    for(int i=0;i<n;i++)rows[5*i+4]=keep[i];
}
