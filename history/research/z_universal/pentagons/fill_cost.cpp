// Size diagnostic only. Grow T and unresolved A/Z across the exposed sides
// of an entire oriented P subcomplex. No previously reported PPs as input.
#include <random>
#include <iomanip>
#define PP_STRATUM_PLANTED
#include "../../pp_stratum/rules.hpp"
#include "../../pp_stratum/planted.hpp"

namespace {
using filling::Surface;
using filling::bit;
using filling::first;

SymState make_seed(int p, int contact, int v, const Data& d) {
    // A path of pentagons with isolated point identifications. Each internal
    // pentagon uses slots 0 and 2. The remaining pentagons are disjoint.
    if(contact<0 || contact>=p || v<5*p-contact) throw invalid_argument("seed");
    Body b;
    int fresh=0;
    for(int j=0;j<p;++j) {
        Face f{4,{},words[4]};
        for(int i=0;i<5;++i)
            f.v.push_back((j>0 && j<=contact && i==0) ? b.back().v[2] : fresh++);
        b.push_back(f);
    }
    Surface t;
    if(!t.build(b,v))throw logic_error("seed surface");
    SymState s{{b,t.boundary,-1},vector<uint8_t>(p,0)};
    SymWork test;
    if(!pp_stratum::accept(s,d,test))throw logic_error("seed rejected");
    return s;
}

// For each connected component and each of its outside boundary walks,
// the disk across that walk contains a union of whole other components.
// Count each P in the disk, plus the exceptional vertex if inside.
// In normalized angle units Euler gives K = 6 + sum(gap_i - 3).
bool regions(const SymState& s,const Surface& t,int v,const int *lo,const int *hi,
             const RimWedges& rw,FillHint& hint) {
    int mass[60]{},possible[60]{},reachable[60]{};
    for(const auto& f:s.topology.body)if(f.v.size()==5)++mass[t.component[f.v[0]]];
    for(int x=0;x<t.n;++x)if(!t.p[x])++mass[t.component[x]];
    for(int a=0;a<t.n;++a)if(mass[a]) {
        possible[a]=(v>t.n)?3:1; // exceptional vertex still to be placed
        for(int b=0;b<t.n;++b)if(mass[b] && a!=b)
            possible[a]|=possible[a]<<mass[b];
        reachable[a]=1;
    }
    int visits[60]{}, best=-1;
    for(const auto& r:t.boundary){
        int L=int(r.size()),a=t.component[r[0]],low=6-3*L,high=low;
        int occ[60]{};
        for(int x:r)++occ[x];
        vector<int> forced(L);
        int ears=0;
        for(int i=0;i<L;++i){
            int x=r[i], b=occ[x];
            if(b){
                int n=t.corners[x], other=t.parts[x]-b, target=t.p[x]?6:5;
                low+=max(b,target-hi[x]-(other?2*(5-n-b):0));
                high+=min(2*(5-n-other),target-lo[x]-other);
                occ[x]=0;
            }
            const auto& g=rw.gaps[x][visits[x]++];
            forced[i]=!g.angle_masks[1]&&!g.angle_masks[2];
            ears+=bool(g.angle_masks[3]);
        }
        low=max(low,0);high=min(high,12-mass[a]);
        // A dissection of an empty disk of size >4 has at least two leaf
        // faces in the dual tree, each using a full corner on this walk.
        if(L>4 && ears<2)low=max(low,1);
        int ks=0,total=0;
        for(int k=low;k<=high;++k)if(possible[a]>>k&1){
            ks|=1<<k;
            total|=reachable[a]<<k;
        }
        if(!ks)return false;
        reachable[a]=total&8191;
        for(int i=0;i<L;++i) {
            int j=(i+1)%L;
            // Three consecutive single-sector gaps would belong to
            // one polygon with >=4 sides on a longer boundary.
            if(L>4 && forced[i] && forced[j] && forced[(i+2)%L])return false;
            int score=10000*(forced[i]+forced[j])+1000*(ks==1)
                +100*(t.corners[r[i]]+t.parts[r[i]])+10*t.corners[r[j]]-L;
            if(score>best){
                best=score;hint.u=r[i];hint.v=r[j];
                hint.previous=r[(i+L-1)%L];hint.next=r[(i+2)%L];
                hint.before=forced[i]?1:3;hint.after=forced[j]?1:3;
            }
        }
    }
    for(int a=0;a<t.n;++a)if(mass[a] && !(reachable[a]>>(12-mass[a])&1))return false;
    return true;
}

// Write angles as multiples of 60, replacing each P corner by 2.
// At P=12 every vertex has six units. At P=11 one vertex has five.
// The domain at each Q represents complete markings, throughout.
bool gaps(const SymState& s,const Surface& surf,int v,RimWedges& out,FillHint* hint) {
    int lo[60]{},hi[60]{};
    for(int f=0;f<int(s.topology.body.size());++f) {
        const auto& vs=s.topology.body[f].v;
        for(int j=0;j<int(vs.size());++j) {
            int x=vs[j];
            if(vs.size()==4) {
                lo[x]+=(s.domains[f]&sym_angle_mask(j,0))?1:2;
                hi[x]+=(s.domains[f]&sym_angle_mask(j,3))?2:1;
            } else {
                lo[x]+=vs.size()==5?2:1;
                hi[x]+=vs.size()==5?2:1;
            }
        }
    }
    // For the eleven-pentagon seed tested here the exceptional vertex
    // is the unique vertex outside the pentagons.
    for(int x=0;x<surf.n;++x)if(!surf.parts[x]) {
        int target=surf.p[x]?6:5;
        if(lo[x]>target || hi[x]<target)return false;
    }
    for(const auto& r:surf.boundary)for(int i=0;i<int(r.size());++i){
        const int x=r[i], k=surf.parts[x], n=surf.corners[x];
        auto& g=out.gaps[x][out.count[x]++];
        g.left=r[(i+r.size()-1)%r.size()];g.right=r[(i+1)%r.size()];
        bool any=false;
        int target=surf.p[x]?6:5;
        for(int len=1;len<=5-n-(k-1);++len)for(int a=1;a<=2;++a){
            // A selected sector and the other len-1 sectors in this gap.
            // Each other gap contains at least one more sector.
            if(lo[x]+a+(len-1)+(k-1)>target)continue;
            int extra=k>1?5-n-len:0;
            if(hi[x]+a+2*(len-1+extra)<target)continue;
            for(int pos=1;pos<=len;++pos)RimWedges::add(g,len,pos,a==1?0:3);
            any=true;
        }
        if(!any)return false;
    }
    return !hint || regions(s,surf,v,lo,hi,out,*hint);
}

template<class Emit> void visit(const SymState& s,const Data& d,int v,int p,int q,int depth,
                               bool regional,SymWork& w,filling::FillWork& work,Emit emit) {
    Surface surf;
    if(!surf.build(s.topology.body,v))throw logic_error("open surface");
    RimWedges rw;
    FillHint hint;
    if(!gaps(s,surf,v,rw,regional?&hint:nullptr))return;
    hint.quadrangle=126;
    if(q>=0){
        int used=count_if(s.domains.begin(),s.domains.end(),[](uint8_t m){return m!=0;});
        if(used==q)hint.quadrangle=0;
        if(depth-used==2*v-4-3*p-2*q)hint.triangle=false;
    }
    filling::children(s,surf,d,work,[&](SymState& t){
        if(!pp_stratum::accept(t,d,w))return;
        emit(t);
    },&hint,true,&rw);
}

void exact(const Data& d,int p,int c,int v,int q,int limit,bool regional) {
    filling::angular=false;
    vector<filling::FillWork> work(limit);
    vector<long long> parents(limit),children(limit),closed(limit);
    SymWork w;
    const auto begin=clock();
    auto dfs=[&](auto&& self,const SymState& s,int depth)->void{
        ++parents[depth];
        visit(s,d,v,p,q,depth,regional,w,work[depth],[&](SymState& t){
            if(t.topology.holes.empty()){++closed[depth];return;}
            ++children[depth];
            if(depth+1<limit)self(self,t,depth+1);
        });
    };
    dfs(dfs,make_seed(p,c,v,d),0);
    long long nodes=0;
    for(int i=0;i<limit;++i){
        nodes+=parents[i];
        cout<<0<<','<<i<<','<<parents[i]<<','<<work[i].proposed<<','<<work[i].planar<<','<<children[i]<<','
            <<closed[i]<<",1,"<<nodes<<',';
        if(i+1==limit)cout<<(clock()-begin)/double(CLOCKS_PER_SEC);
        cout<<endl;
    }
}

void trial(const Data& d,int p,int c,int v,int q,int width,int max_depth,int seed,bool regional) {
    mt19937_64 rng(seed);
    vector<SymState> lev{make_seed(p,c,v,d)},next;
    long double weight=1, nodes=0;
    filling::angular=false;
    for(int depth=0;depth<max_depth && !lev.empty();++depth){
        const auto begin=clock();
        long long count=0,terminal=0;
        nodes+=weight*lev.size();
        SymWork w;
        filling::FillWork work;
        for(const auto& s:lev){
            visit(s,d,v,p,q,depth,regional,w,work,[&](SymState& t){
                if(t.topology.holes.empty()){++terminal;return;}
                auto idx=count++;
                if(idx>=width)idx=uniform_int_distribution<long long>(0,idx)(rng);
                if(idx<width){
                    if(idx==int(next.size()))next.push_back(t);
                    else next[idx]=t;
                }
            });
        }
        double cpu=(clock()-begin)/double(CLOCKS_PER_SEC);
        cout<<seed<<','<<depth<<','<<lev.size()<<','<<work.proposed<<','<<work.planar<<','<<count<<','<<terminal<<','
            <<setprecision(14)<<weight<<','<<nodes<<','<<cpu<<endl;
        if(count>width)weight*=static_cast<long double>(count)/width;
        next.swap(lev);next.clear();
    }
}
}

int main(int argc,char**argv){
    if(argc!=9 || (string(argv[8])!="local" && string(argv[8])!="regions"))throw invalid_argument("V P contacts Q(-1 for all) width depth trials local|regions");
    int v=stoi(argv[1]),p=stoi(argv[2]),c=stoi(argv[3]),q=stoi(argv[4]),width=stoi(argv[5]);
    if(p<11 || p>12 || v!=5*p-c+(12-p) || width<0 || stoi(argv[6])<1)throw invalid_argument("scope");
    Data d=pp_stratum::rules(v,p);
    cout<<"trial,depth,parents,proposed,planar,children,terminal,weight,nodes,cpu"<<endl;
    if(!width){ exact(d,p,c,v,q,stoi(argv[6]),string(argv[8])=="regions"); return 0; }
    for(int i=0;i<stoi(argv[7]);++i)trial(d,p,c,v,q,width,stoi(argv[6]),i+170011,string(argv[8])=="regions");
}
