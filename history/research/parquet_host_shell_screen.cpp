// Fast exact necessary-condition screen for one physical vertex count.
// Reads headerless plantri planar_code. The Python wrapper supplies the
// exact equality table for trivalent dihedrals and verified host symmetries.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
struct Host;
extern "C" Host *placement_host(int,const int *,int,const int *);
extern "C" void release_host(Host *);
extern "C" bool placement_find(const Host *,int,const int *,int *,unsigned long long *);

using Count=unsigned long long;
const array<int,4> degrees={60,90,108,120};
int fold[4][4][4];
struct Totals {
    Count graphs=0, eligible=0, angular=0, incompatible=0, bad_metric=0, no_host=0, retained=0;
};

struct EqualSides {
    vector<int> parent;
    explicit EqualSides(int n):parent(n) {iota(parent.begin(),parent.end(),0);}
    int root(int x) {while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}return x;}
    void join(int x,int y){parent[root(x)]=root(y);}
};

struct Ring {vector<int> vertices,edges,corners; int word=0;};
struct Graph {
    int n,edge_count=0;
    vector<vector<int>> neighbors;
    vector<Ring> rings;
    vector<int> quadrilaterals,angles,sum,unmarked;
    vector<vector<int>> at_vertex;
    vector<pair<array<int,3>,array<int,3>>> paired_ends;
    map<vector<int>,bool> host_fit;
    const Host *host;
    Totals &counts;
    ostream *output;

    Graph(int n,const Host *h,Totals &counts,ostream *output):
        n(n),neighbors(n),sum(n),unmarked(n),at_vertex(n),host(h),counts(counts),output(output) {
        for(auto &list:neighbors) {
            int c;
            while((c=getchar())!=0) {
                if(c<1 || c>n)throw runtime_error("invalid planar_code");
                list.push_back(c-1);
            }
        }
    }

    void extract_faces() {
        vector<vector<int>> e(n,vector<int>(n,-1)),corn(n,vector<int>(n,-1));
        for(int v=0;v<n;v++)for(int w:neighbors[v])if(e[v][w]<0)e[v][w]=e[w][v]=edge_count++;
        for(int v=0;v<n;v++)for(int w:neighbors[v]){
            if(corn[v][w]>=0)continue;
            Ring r;
            int a=v,b=w;
            do {
                int id=angles.size();
                corn[a][b]=id;
                r.vertices.push_back(a);
                r.edges.push_back(e[a][b]);
                r.corners.push_back(id);
                at_vertex[a].push_back(id);
                angles.push_back(-1);
                const auto &list=neighbors[b];
                auto j=find(list.begin(),list.end(),a)-list.begin();
                int c=list[(j+1)%list.size()];
                a=b; b=c;
            }while(a!=v || b!=w);
            int size=r.vertices.size();
            if(size<3 || size>5)throw runtime_error("unexpected face size");
            if(size==4){
                quadrilaterals.push_back(rings.size());
                for(int v:r.vertices)unmarked[v]++;
            }else{
                int type=size==3?0:2;
                for(size_t j=0;j<r.vertices.size();j++){
                    angles[r.corners[j]]=type;
                    sum[r.vertices[j]]+=degrees[type];
                }
            }
            rings.push_back(r);
        }
        auto corner_triple=[&](int v,int w){
            const auto &l=neighbors[v];
            auto j=find(l.begin(),l.end(),w)-l.begin();
            // Following the embedding, the two corners at edge vw are
            // the outgoing corner vw and the one whose incoming edge is wv.
            return array<int,3>{corn[v][w],corn[v][l[(j+1)%3]],corn[v][l[(j+2)%3]]};
        };
        for(int v=0;v<n;v++)if(neighbors[v].size()==3)
            for(int w:neighbors[v])if(v<w && neighbors[w].size()==3)
                paired_ends.push_back({corner_triple(v,w),corner_triple(w,v)});
    }

    bool edge_folds_agree() const {
        auto value=[&](const auto &corners){return fold[angles[corners[0]]][angles[corners[1]]][angles[corners[2]]];};
        for(const auto &pair:paired_ends)if(value(pair.first)!=value(pair.second))return false;
        return true;
    }

    bool possible_lengths() const {
        EqualSides eq(edge_count);
        vector<array<int,3>> sums;
        for(const auto &r:rings){
            const auto &e=r.edges;
            if(e.size()==3){
                eq.join(e[0],e[1]);eq.join(e[0],e[2]);
            }else if(e.size()==4){
                if(r.word==0 || angles[r.corners[0]]==angles[r.corners[2]]){
                    eq.join(e[0],e[2]);eq.join(e[1],e[3]);
                }else{
                    int long_base=0;
                    while(angles[r.corners[long_base]]!=0 || angles[r.corners[(long_base+1)%4]]!=0)++long_base;
                    eq.join(e[(long_base+1)%4],e[(long_base+3)%4]);
                    sums.push_back({e[long_base],e[(long_base+2)%4],e[(long_base+1)%4]});
                }
            }
        }
        // Each 60/120 isosceles trapezoid satisfies long = short + leg.
        for(auto x:sums)if(eq.root(x[0])==eq.root(x[1]) || eq.root(x[0])==eq.root(x[2]))return false;
        return true;
    }

    bool fits_host() {
        vector<int> rectangles;
        for(int i:quadrilaterals)if(!rings[i].word)rectangles.push_back(i);
        auto prior=host_fit.find(rectangles);
        if(prior!=host_fit.end())return prior->second;
        vector<int> data,witness(2+n+24);
        for(const auto &r:rings){
            int size=r.vertices.size();
            data.push_back(size==5?5:(size==4 && !r.word?4:0));
            data.push_back(size);
            data.insert(data.end(),r.vertices.begin(),r.vertices.end());
        }
        Count stats[2];
        return host_fit[rectangles]=placement_find(host,rings.size(),data.data(),witness.data(),stats);
    }

    void assign(size_t i) {
        if(i==quadrilaterals.size()){
            for(int v=0;v<n;v++)for(int c:at_vertex[v])if(2*degrees[angles[c]]>=sum[v])return;
            ++counts.angular;
            if(!edge_folds_agree()){++counts.incompatible;return;}
            if(!possible_lengths()){++counts.bad_metric;return;}
            if(!fits_host()){++counts.no_host;return;}
            ++counts.retained;
            if(output){
                if(!emitted_faces) {
                    *output<<"G";
                    for(const auto &r:rings) {
                        *output<<" "<<r.vertices.size();
                        for(int v:r.vertices)*output<<" "<<v;
                    }
                    *output<<"\n";emitted_faces=true;
                }
                *output<<"M";
                for(int f:quadrilaterals)*output<<" "<<rings[f].word;
                *output<<"\n";
            }
            return;
        }
        Ring &r=rings[quadrilaterals[i]];
        for(int v:r.vertices)--unmarked[v];
        for(int mask: {0,3,5,6,9,10,12}){
            bool valid=true;
            for(int j=0;j<4;j++){
                int type=mask==0?1:((mask>>j)&1?3:0);
                int v=r.vertices[j];
                angles[r.corners[j]]=type;
                sum[v]+=degrees[type];
                valid &= sum[v]+60*unmarked[v]<360;
            }
            r.word=mask;
            if(valid)assign(i+1);
            for(int j=0;j<4;j++)sum[r.vertices[j]]-=degrees[angles[r.corners[j]]];
        }
        for(int v:r.vertices)++unmarked[v];
    }
    bool emitted_faces=false;

    void process(){
        if(any_of(neighbors.begin(),neighbors.end(),[](const auto &l){return l.size()>5;}))return;
        ++counts.eligible;
        extract_faces();
        for(int v=0;v<n;v++)if(sum[v]+60*unmarked[v]>=360)return;
        assign(0);
    }
};

int main(int argc,char **argv){
    if(argc!=2 && argc!=3)throw runtime_error("expected configuration and optionally a candidate file");
    ifstream cfg(argv[1]);
    int n,na;
    if(!(cfg>>n>>na) || n<4 || n>12 || na<1)throw runtime_error("invalid config");
    vector<int> adj(n),autos(na*n);
    for(int &k:adj)cfg>>k;
    for(int &k:autos)cfg>>k;
    for(auto &a:fold)for(auto &b:a)for(int &v:b)cfg>>v;
    if(!cfg)throw runtime_error("incomplete config");
    Host *host=placement_host(n,adj.data(),na,autos.data());
    ofstream output;
    if(argc==3)output.open(argv[2]);
    Totals totals;
    while(true){
        int size=getchar();
        if(size==EOF)break;
        if(size<4 || size>60)throw runtime_error("bad graph order");
        Graph g(size,host,totals,argc==3?&output:nullptr);
        ++totals.graphs;g.process();
    }
    release_host(host);
    cout<<"{\"graphs\":"<<totals.graphs<<",\"eligible\":"<<totals.eligible<<",\"raw_angular\":"<<totals.angular
        <<",\"incompatible_trivalent_folds\":"<<totals.incompatible<<",\"contradictory_side_lengths\":"<<totals.bad_metric
        <<",\"no_host_after_screens\":"<<totals.no_host<<",\"retained_labelled_markings\":"<<totals.retained<<"}\n";
    if(!cout || (argc==3 && !output))throw runtime_error("write failed");
}
