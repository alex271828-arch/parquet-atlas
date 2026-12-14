// Verify all balanced rim cuts of each independently emitted closed map.
// A cut has one unoriented simple cycle; vertex automorphisms of the whole
// angle-marked map act on cut edges, including reflections.
#define AZ345_JOIN_LIBRARY_SUPPORT
#include "parquet_az345_join_library.cpp"

namespace audit {
using namespace join_library;

string record(const string &line,bool native){
    istringstream in(line);string field,code;
    if(native) {in>>field;if(field!="advance" && field!="deferred")throw runtime_error("invalid native verdict");}
    while(in>>field){
        vector<int> corners;istringstream pairs(field);string val;
        while(getline(pairs,val,',')){
            size_t slash=val.find('/');
            if(slash==string::npos)throw runtime_error("invalid disk field");
            corners.push_back(8*stoi(val.substr(0,slash))+stoi(val.substr(slash+1)));
        }
        code.push_back(char(corners.size()));
        for(int c:corners)code.push_back(char(c));
    }
    return code;
}

Ring flag_labels(const Graph &g,int fi,int pos,int sign,int n){
    Ring ordering;vector<bool> named(n),seen(g.faces.size());seen[fi]=true;
    vector<pair<int,int>> pending{{fi,pos}};
    for(size_t j=0;j<pending.size();++j){
        auto [f,p]=pending[j];auto &v=g.faces[f].v;int m=v.size();
        for(int k=0;k<m;++k){int t=(p+k*sign+m)%m,a=v[t],b=v[(t+sign+m)%m];
            if(!named[a]){ordering.push_back(a);named[a]=true;}
            int d=(sign>0?g.dir[b][a]:g.dir[a][b])-1;
            if(!seen[d/8]){seen[d/8]=true;pending.emplace_back(d/8,(d%8+(sign<0))%g.faces[d/8].v.size());}
        }
    }
    return ordering;
}

struct Counts{uint64_t covered=0,models=0,cycles=0,orbits=0,covered_cycles=0,covered_orbits=0;
    map<int,uint64_t> shortest,marked_by_length,shortest_marked;};

void check(const string &line,const unordered_set<string> &library,const map<Ring,int>&ids,Counts &total,int rim_cap) {
    Graph g;int n=load(record(line,true),g,ids);
    vector<Ring> neighbors(n);
    vector<pair<int,int>> edge_ends;int edge_id[32][32]={};
    for(int a=0;a<n;++a)for(int b=a+1;b<n;++b)if(g.dir[a][b]){
        edge_id[a][b]=edge_id[b][a]=edge_ends.size();
        edge_ends.emplace_back(a,b);neighbors[a].push_back(b);neighbors[b].push_back(a);
    }
    if(edge_ends.size()>63)throw runtime_error("too many edges");
    const Ring baseline=flag_code(g,0,0,1);
    Ring source=flag_labels(g,0,0,1,n);
    vector<Ring> group;
    for(int f=0;f<int(g.faces.size());++f)
        if(g.faces[f].v.size()==g.faces[0].v.size())
            for(int sign:{-1,1})for(int pos=0;pos<int(g.faces[f].v.size());++pos){
                if(flag_code(g,f,pos,sign)!=baseline)continue;
                Ring to=flag_labels(g,f,pos,sign,n),mapping(n),edges;
                for(int i=0;i<n;++i)mapping[source[i]]=to[i];
                for(auto [a,b]:edge_ends)edges.push_back(edge_id[mapping[a]][mapping[b]]);
                group.push_back(std::move(edges));
            }
    uint64_t balanced=0,covered=0;int shortest=100;map<int,uint64_t> marked;
    auto cycle=[&](uint64_t edge_mask,int r) {
        if(r>rim_cap)return;
        bool representative=true;
        for(const auto &perm:group) {
            uint64_t image=0;
            for(uint64_t s=edge_mask;s;s&=s-1)image|=1ULL<<perm[__builtin_ctzll(s)];
            if(image<edge_mask){representative=false;break;}
        }
        vector<int> side(g.faces.size());Ring work{0};side[0]=1;
        for(size_t i=0;i<work.size();++i){
            auto &face=g.faces[work[i]];
            for(size_t j=0;j<face.v.size();++j){
                int a=face.v[j],b=face.v[(j+1)%face.v.size()];
                if(edge_mask & (1ULL<<edge_id[a][b]))continue;
                int other=(g.dir[b][a]-1)/8;
                if(!side[other]){side[other]=1;work.push_back(other);}
            }
        }
        uint64_t verts[2]{};
        for(size_t f=0;f<side.size();++f)verts[side[f]]|=g.faces[f].mask;
        int na=__builtin_popcountll(verts[0]),nb=__builtin_popcountll(verts[1]);
        if(na+nb!=n+r)throw logic_error("cycle split");
        if(abs(na-nb)>1)return;
        balanced++;total.cycles++;if(representative)total.orbits++;
        bool present=true;
        for(int want:{0,1}){
            Graph child;
            for(size_t f=0;f<side.size();++f)if(side[f]==want){
                const auto &fc=g.faces[f];child.push(fc.v,fc.word,fc.mask);
            }
            present&=library.count(canonical(child,Rim(child)))>0;
        }
        if(present){shortest=min(shortest,r);if(representative){total.marked_by_length[r]++;marked[r]++;}covered++;total.covered_cycles++;if(representative)total.covered_orbits++;}
    };
    auto paths=[&](auto &&self,int start,int previous,uint64_t used,uint64_t edges,int first,int len)->void{
        for(int y:neighbors[previous]){
            if(y<start)continue;
            uint64_t e=1ULL<<edge_id[previous][y];
            if(y==start){if(len>=3 && first<previous)cycle(edges|e,len);continue;}
            if(used & (1ULL<<y))continue;
            self(self,start,y,used|(1ULL<<y),edges|e,len==1?y:first,len+1);
        }
    };
    for(int i=0;i<n;++i)paths(paths,i,i,1ULL<<i,0,-1,1);
    total.models++;total.covered+=(covered>0);total.shortest[shortest]++;total.shortest_marked[shortest]+=marked[shortest];
    if(!covered || covered!=balanced)cerr<<"V="<<n<<" balanced="<<balanced<<" covered="<<covered<<" "<<line<<'\n';
}
}
int main(int argc,char **argv){
    try{
        if(argc!=2 && argc!=3)throw invalid_argument("usage: audit library_directory [max_rim] < native_candidates");
        int rim_cap=argc==3?stoi(argv[2]):61;
        using namespace audit;
        load_words();map<Ring,int> ids;
        for(size_t w=0;w<words.size();++w)ids[Ring(words[w].a.begin(),words[w].a.begin()+words[w].n)]=w;
        unordered_set<string> lib;string line;
        for(const auto &f:filesystem::directory_iterator(argv[1]))if(f.path().extension()==".disks"){
            ifstream source(f.path());while(getline(source,line))lib.insert(record(line,false));
        }
        Counts c;
        while(getline(cin,line))check(line,lib,ids,c,rim_cap);
        cout<<"models="<<c.models<<" covered="<<c.covered<<" balanced_cycles="<<c.cycles<<" library_cycles="<<c.covered_cycles<<" balanced_cut_orbits="<<c.orbits<<" library_cut_orbits="<<c.covered_orbits<<'\n';
        for(auto [r,num]:c.shortest)cout<<" shortest_r"<<r<<"="<<num;
        for(auto [r,num]:c.shortest_marked)cout<<" shortest_marked_r"<<r<<"="<<num;
        for(auto [r,num]:c.marked_by_length)cout<<" marked_r"<<r<<"="<<num;
        cout<<'\n';
        return c.models>0 && c.covered==c.models && c.orbits==c.covered_orbits?0:1;
    }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
