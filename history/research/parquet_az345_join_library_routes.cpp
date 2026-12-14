// Link with the AZ345 plantri plugin; run AZ345_DISK_LIBRARY=... routes -pf5u V.
// One balanced seam per unmarked host. A directed boundary flag fixes every
// vertex of a cap, so each distinct rooted marking is one assignment on it.
#define AZ345_JOIN_LIBRARY_SUPPORT
#include "parquet_az345_join_library.cpp"
#include "parquet_az345_join_outer_shortcut.hpp"

namespace routes {
using namespace join_library;
using Counts = uint64_t;
using Profile = array<uint16_t,13>;

struct Cap {
    map<Profile,Counts> profiles;
    Counts assignments=0;
};
struct PairClass {
    int length=0;
    Counts multiplicity=0;
};
map<pair<string,string>,PairClass> requests;
unordered_map<string,Cap> catalogue;
set<pair<int,int>> sizes_needed;
map<Ring,int> word_ids;
map<int,int> empty_word;
Counts raw=0, indexed_disks=0;
int hosts=0;

void initialize(){
    load_words();
    for(int i=0;i<int(words.size());++i){
        const auto &w=words[i];
        word_ids[Ring(w.a.begin(),w.a.begin()+w.n)]=i;
        if(all_of(w.a.begin(),w.a.begin()+w.n,[&](int a){return a==w.n;}))
            empty_word[w.n]=i;
    }
}

struct Encoding{string bare,labels;};
Encoding rooted(const Graph &g,const Ring &rim,int p,int sign){
    int r=rim.size(),a=rim[p],b=rim[(p+sign+r)%r];
    int d=(sign>0?g.dir[a][b]:g.dir[b][a])-1;
    if(d<0)throw logic_error("flag is not a rim dart");
    vector<pair<int,int>> faces{{d/8,(d%8+(sign<0))%g.faces[d/8].v.size()}};
    unsigned seen=1u<<(d/8);
    array<int,61> labels;labels.fill(-1);int next=0;
    Encoding out;
    for(size_t i=0;i<faces.size();++i){
        auto [f,pos]=faces[i];const auto &fc=g.faces[f];int m=fc.v.size();
        out.bare.push_back(char(64+m));
        for(int j=0;j<m;++j){
            int k=(pos+sign*j+m)%m,x=fc.v[k],y=fc.v[(k+sign+m)%m];
            if(labels[x]<0)labels[x]=next++;
            out.bare.push_back(char(labels[x]));
            out.labels.push_back(char(words[fc.word].a[k]));
            int other=(sign>0?g.dir[y][x]:g.dir[x][y])-1;
            if(other<0 || (seen & (1u<<(other/8))))continue;
            seen|=1u<<(other/8);
            faces.emplace_back(other/8,(other%8+(sign<0))%g.faces[other/8].v.size());
        }
    }
    if(faces.size()!=g.faces.size())throw logic_error("disconnected cap");
    return out;
}

void select(int n,int nf,const unsigned char *sizes,const unsigned char *cycles){
    if(!hosts++)initialize();
    unsigned inside=0;
    int r=az345_outer_shortcut::shortest(n,nf,sizes,cycles,&inside);
    array<Graph,2> sides;
    unsigned used[2]{};const unsigned char *p=cycles;
    Counts assignments=1;
    for(int f=0;f<nf;++f){
        int side=(inside>>f)&1,m=sizes[f];Ring vs(p,p+m);p+=m;
        uint64_t mask=0;for(int x:vs)mask|=1ULL<<x;
        sides[side].push(vs,empty_word.at(m),mask);used[side]|=mask;
        if(m==4)assignments*=7;
    }
    raw+=assignments;
    array<string,2> keys;
    for(int i:{0,1}){
        auto rim=Rim(sides[i]).v;
        if(int(rim.size())!=r)throw logic_error("misidentified seam");
        int p0=min_element(rim.begin(),rim.end())-rim.begin();
        int sign=rim[(p0+1)%r]<rim[(p0+r-1)%r]?1:-1;
        keys[i]=rooted(sides[i],rim,p0,sign).bare;
        catalogue.try_emplace(keys[i]);
        sizes_needed.insert({__builtin_popcount(used[i]),r});
    }
    if(keys[1]<keys[0])swap(keys[0],keys[1]);
    auto &request=requests[{keys[0],keys[1]}];request.length=r;++request.multiplicity;
}

void index(const string &line){
    istringstream row(line);string word;Graph g;unsigned used=0;
    while(row>>word){
        Ring vs,angles;uint64_t mask=0;
        for(size_t i=0;i<word.size();){
            size_t slash=word.find('/',i),end=word.find(',',slash);
            if(slash==string::npos)throw runtime_error("bad input record");
            int x=stoi(word.substr(i,slash-i)),a=stoi(word.substr(slash+1,end-slash-1));
            vs.push_back(x);angles.push_back(a);mask|=1ULL<<x;
            if(end==string::npos)break;
            i=end+1;
        }
        g.push(vs,word_ids.at(angles),mask);used|=mask;
    }
    auto rim=Rim(g).v;int r=rim.size();
    if(!sizes_needed.count({__builtin_popcount(used),r}))return;
    ++indexed_disks;
    // Two flags on a disk can give the same marking in one fixed rooted chart
    // exactly when both rooted topology and all rooted corner labels agree.
    set<pair<string,string>> seen;
    for(int i=0;i<r;++i)for(int sign:{-1,1}){
        auto key=rooted(g,rim,i,sign);auto found=catalogue.find(key.bare);
        if(found==catalogue.end() || !seen.emplace(std::move(key.bare),std::move(key.labels)).second)continue;
        Profile prof{};
        for(int j=0;j<r;++j)prof[j]=g.sum[rim[(i+sign*j+r)%r]];
        ++found->second.profiles[prof];++found->second.assignments;
    }
}
struct Report {Counts hosts=0,nonempty=0,pairs=0,angle=0,sides=0,largest=0,largest_product=0;};
void report(){
    auto dir=getenv("AZ345_DISK_LIBRARY");
    if(!dir || !filesystem::is_directory(dir))throw runtime_error("set AZ345_DISK_LIBRARY to the half-disk catalogue directory");
    set<int> weights;for(auto [v,r]:sizes_needed)weights.insert(2*v-r-2);
    for(int w:weights){
        ostringstream file;file<<'w'<<setw(2)<<setfill('0')<<w<<".disks";
        ifstream in(filesystem::path(dir)/file.str());
        if(!in)throw runtime_error("missing "+file.str());
        string line;while(getline(in,line))index(line);
    }
    map<int,Report> by_rim;
    for(const auto &[pair,request]:requests){
        const auto &a=catalogue.at(pair.first),&b=catalogue.at(pair.second);
        auto count=request.multiplicity; Counts prod=a.assignments*b.assignments,ok=0;
        for(const auto &[ap,ac]:a.profiles)for(const auto &[bp,bc]:b.profiles){
            bool fits=true;for(int i=0;i<request.length;++i)if(ap[i]+bp[i]>=360){fits=false;break;}
            if(fits)ok+=ac*bc;
        }
        for(int length:{0,request.length}){
            auto &v=by_rim[length];
            v.hosts+=count;if(prod)v.nonempty+=count;v.pairs+=prod*count;v.angle+=ok*count;
            v.sides+=(a.assignments+b.assignments)*count;
            v.largest=max({v.largest,a.assignments,b.assignments});v.largest_product=max(v.largest_product,prod);
        }
    }
    cout<<"distinct_rooted_cap_requests="<<catalogue.size()<<" distinct_request_pairs="<<requests.size()
        <<" disk_records_in_size_buckets="<<indexed_disks<<" unconstrained_host_assignments="<<raw<<'\n';
    cout<<"rim hosts two_nonempty_sides assignments_both_lists largest_list largest_product sum_products angular_passes\n";
    for(const auto &[r,v]:by_rim)cout<<r<<' '<<v.hosts<<' '<<v.nonempty<<' '<<v.sides<<' '<<v.largest<<' '<<v.largest_product<<' '<<v.pairs<<' '<<v.angle<<'\n';
}
}
extern "C" void az345_host(int n,int nf,const unsigned char*sizes,const unsigned char*cycles,int,const unsigned char*,int){
    routes::select(n,nf,sizes,cycles);
}
extern "C" void az345_summary(int,int,int){routes::report();}
