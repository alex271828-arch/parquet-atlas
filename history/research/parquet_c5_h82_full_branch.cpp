// Count arity-labelled second layers of H82 using deterministic disk peeling.
// Input is one embedded first-layer disk. New faces may contact several rim arcs
// and split the remaining exterior into multiple holes. Initial rim quotients
// are a separate input. A bounded DFS reports the labelled leaves visited only.
// c++ -O3 -std=c++17 research/parquet_c5_h82_full_branch.cpp -o /tmp/h82-full
// /tmp/h82-full 'TTT TTT TTT TTT TTT' 111111111111111 10000 [depth=100]
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"
#include <iomanip>
#include <random>
using WordSet = unsigned short;
using WordSets = array<WordSet,100>;
#include "parquet_c5_h82_growth_z_support.hpp"
#include "parquet_c5_h82_growth_p_support.hpp"
using Holes = vector<Ring>;
array<WordSet,6> arity_domain{};
array<array<unsigned char,5>,512> corner_angles{};
array<array<array<WordSet,16>,5>,512> retain{};
struct StarState {array<unsigned char,5> angle{}; int defect=1000;};
unordered_map<unsigned,StarState> memo;
void tables(){
    load_words();
    if(words.size()!=9) throw logic_error("expected 9 rooted words");
    for(int w=0;w<int(words.size());++w)arity_domain[words[w].n]|=1<<w;
    for(int d=1;d<512;++d)for(int j=0;j<5;++j){
        for(int w=0;w<9;++w)if((d>>w&1)&&j<words[w].n)corner_angles[d][j]|=1<<(words[w].a[j]-3);
        for(int mask=1;mask<16;++mask) for(int w=0;w<9;++w)
            if((d>>w&1)&&j<words[w].n&&(mask>>(words[w].a[j]-3)&1))retain[d][j][mask]|=1<<w;
    }
    h82::wedge_word={h82::word_id({3,3,3}),h82::word_id({3,6,3,6}),h82::word_id({3,3,6,6}),h82::word_id({3,6,6,3})};h82::panel_z=h82::wedge_word[2];
}
const StarState &star(const array<unsigned char,5>& a,int n,int holes){
    unsigned key=holes;
    for(int i=0;i<5;++i)key=16*key+a[i];
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    StarState out;
    array<int,5> chosen{};
    auto enumerate=[&](auto&& self,int i,int total,int largest)->void{
        if(total>=360)return;
        if(i>=n+holes && i>=3 && 2*largest<total){
            out.defect=min(out.defect,360-total);
            for(int j=0;j<n;++j)out.angle[j]|=1<<chosen[j];
        }
        if(i==5 || (!holes && i==n))return;
        int opts=i<n?a[i]:15;
        for(int j=0;j<4;++j)if(opts>>j&1){
            int x=angle(3+j);chosen[i]=j;
            self(self,i+1,total+x,max(largest,x));
        }
    };
    enumerate(enumerate,0,0,0);
    return memo.emplace(key,out).first->second;
}
struct Grow {
    unsigned shard_id=0, shard_count=1, split_depth=3;
    uint64_t prefixes=0, orbit_weight=0;
    Graph g;
    int old=0,depth_limit=100;
    array<array<pair<int,int>,5>,61> inc{};
    uint64_t nodes=0,leaves=0,open_leaves=0,dead=0,limit=0,cutoffs=0;
    bool aborted=false,gram=true,sampling=false,global_counts=false;
    mt19937_64 rng{348};
    long double path_weight=1, work=0, orbit_estimate=0;
    uint64_t gram_reject=0,canonical_leaves=0,size_pruned=0;
    array<uint64_t,83> canonical_size{};
    vector<pair<int,int>> sym;
    vector<array<WordSet,16>> joint_parent;
    vector<Ring> target_faces;
    map<pair<int,int>,pair<int,int>> target_dart;
    array<int,61> target_vertex{};
    void load_target(){
        const char *path=getenv("H82_TARGET_FILE");if(!path)return;
        ifstream in(path);int count;
        if(!(in>>count)||count<16||count>92)throw invalid_argument("invalid target size");
        iota(target_vertex.begin(),target_vertex.end(),0);
        for(int i=0;i<count;++i){
            int m;if(!(in>>m)||m<3||m>5)throw invalid_argument("target arity");
            Ring v(m);
            for(int &x:v)if(!(in>>x)||x<0||x>=60)throw invalid_argument("target vertex");
            if(i<16 && v!=g.faces[i].v)throw invalid_argument("target seed incidence");
            for(int j=0;j<m;++j)if(!target_dart.emplace(make_pair(v[j],v[(j+1)%m]),make_pair(i,j)).second)
                throw invalid_argument("duplicate target dart");
            target_faces.push_back(v);
        }
    }
    bool matches_target(const Ring &v,int nv){
        if(target_faces.empty())return true;
        int m=v.size();auto it=target_dart.find({target_vertex[v[0]],target_vertex[v[1]]});
        if(it==target_dart.end())return false;
        auto [f,j]=it->second;const auto& t=target_faces[f];
        if(int(t.size())!=m)return false;
        for(int i=0;i<m;++i){
            int z=t[(j+i)%m],a=v[i];
            if(a<nv){if(target_vertex[a]!=z)return false;}
            else{
                if(find(target_vertex.begin(),target_vertex.begin()+nv,z)!=target_vertex.begin()+nv)return false;
                target_vertex[a]=z;
            }
        }
        return true;
    }
    // Encode an oriented, centrally flagged patch up to renaming vertices. Open
    // darts are simply skipped. The list of face cycles encodes all incidences.
    Ring code(int root_pos,int sign,int nfaces)const{
        array<int,61> names{};names.fill(-1);int next=0;
        array<bool,100> seen{};seen[0]=true;
        vector<pair<int,int>> todo{{0,root_pos}};Ring out;
        for(size_t i=0;i<todo.size();++i){
            auto [f,p]=todo[i];const auto& vertices=g.faces[f].v;
            int m=vertices.size();out.push_back(m);
            for(int j=0;j<m;++j){
                int a=vertices[(p+sign*j+m)%m],b=vertices[(p+sign*(j+1)+2*m)%m];
                if(names[a]<0)names[a]=next++;out.push_back(names[a]);
                int d=(sign==1?g.dir[b][a]:g.dir[a][b])-1;
                if(d<0 || d/8>=nfaces || seen[d/8])continue;
                seen[d/8]=true;
                todo.emplace_back(d/8,(d%8+(sign<0))%g.faces[d/8].v.size());
            }
        }
        if(int(todo.size())!=nfaces)throw logic_error("disconnected face graph");
        return out;
    }
    int stabilizer()const{
        auto fixed=code(0,1,g.faces.size());int aut=0;
        for(auto [i,s]:sym)if((i==0 && s==1)||code(i,s,g.faces.size())==fixed)++aut;
        return aut;
    }
    unsigned canonical_orbit_size()const{
        if(sym.size()==1)return 1;
        const auto fixed=code(0,1,g.faces.size());unsigned equal=1;
        for(auto [i,s]:sym)if(i||s!=1){
            const auto image=code(i,s,g.faces.size());
            if(image<fixed)return 0;
            if(image==fixed)++equal;
        }
        return sym.size()/equal;
    }
    bool grams(const WordSets& d)const{
        Graph fixed;
        for(int f=0;f<int(g.faces.size());++f){
            if(d[f]&(d[f]-1))continue;
            const auto &face=g.faces[f];
            fixed.push(face.v,__builtin_ctz(d[f]),face.mask);
        }
        // All forced words share one angle frame, so removing unresolved faces
        // for the Gram test preserves every possible fully typed continuation.
        return az345_partial_gram::possible(fixed,UINT64_MAX) && fixed.directions_possible()
               && fixed.lengths_possible();
    }
    array<uint64_t,83> levels{},layer_sizes{};
    void add_inc(int i){
        const auto& vs=g.faces[i].v;
        for(int j=0;j<int(vs.size());++j)inc[vs[j]][g.degree[vs[j]]-1]={i,j};
    }
    void seed(const string& shape,const string& masks,WordSets& d,Holes& initial_holes){
        string s;for(char c:shape)if(c=='Q'||c=='T')s+=c;
        if(s.size()!=15||masks.size()!=15)throw invalid_argument("each parent has 15 slots");
        h82::Layer row{};for(int i=0;i<5;++i)row[i]=16*(s[3*i]=='Q')+4*(s[3*i+1]=='Q')+(s[3*i+2]=='Q');
        Graph base;bool explicitly_given=false;
        if(const char* filename=getenv("H82_SEED_FILE")){
            ifstream input(filename);int count;
            if(!(input>>count)||count!=16)throw invalid_argument("expected 16 faces in seed");
            for(int i=0;i<count;++i){
                int n,w;if(!(input>>n)||n<3||n>5)throw invalid_argument("seed arity");
                Ring cycle(n);uint64_t mask=0;
                for(int& v:cycle){
                    if(!(input>>v)||v<0||v>=60)throw invalid_argument("seed vertex");
                    mask|=uint64_t(1)<<v;
                    if(base.degree[v]>=5)throw invalid_argument("seed degree");
                }
                if(!(input>>w)||w<=0||(w&~arity_domain[n]))throw invalid_argument("seed word domain");
                if(__builtin_popcountll(mask)!=n||!base.intersects(cycle,mask))throw invalid_argument("invalid seed contact");
                d[i]=w;base.push(cycle,__builtin_ctz(w),mask);
            }
            string header;if(input>>header){
                int k;if(header!="holes"||!(input>>k)||k<0)throw invalid_argument("invalid seed holes");
                explicitly_given=true;
                for(int i=0;i<k;++i){
                    int n;if(!(input>>n)||n<3||n>190)throw invalid_argument("invalid seed hole size");
                    Ring hole(n);for(int& v:hole)if(!(input>>v)||v<0||v>=60)throw invalid_argument("hole vertex");
                    initial_holes.push_back(std::move(hole));
                }
            }
        }else{
            h82::build(base,row);
            d[0]=arity_domain[5];
            for(int fi=1;fi<16;++fi){
                int slot=fi<=5?3*(fi-1):3*((fi-6)/2)+1+(fi-6)%2;
                int bits=stoi(masks.substr(slot,1),nullptr,16);
                for(int w=0;w<4;++w)if(bits>>w&1)d[fi]|=1<<h82::wedge_word[w];
            }
        }
        if(const char* filename=getenv("H82_FIRST_ROWS")){
            ifstream file(filename);string line;
            while(getline(file,line)){
                if(line.empty())continue;
                istringstream in(line);array<WordSet,16> option{};
                for(int j=0;j<16;++j){
                    int w;if(!(in>>w)||w<0||w>8||!(d[j]&(1<<w)))throw invalid_argument("joint parent words");
                    option[j]=1<<w;
                }
                joint_parent.push_back(option);
            }
            if(joint_parent.empty())throw invalid_argument("empty joint parent file");
        }
        array<int,61> next{};next.fill(-1);int nboundary=0;
        for(int fi=0;fi<16;++fi){
            const auto &f=base.faces[fi];g.push(f.v,f.word,f.mask);add_inc(fi);
            if(!d[fi]||(d[fi]&~arity_domain[f.v.size()]))throw logic_error("invalid first domains");
            for(int j=0;j<int(f.v.size());++j){
                int a=f.v[j],b=f.v[(j+1)%f.v.size()];old=max(old,a+1);
                if(!base.dir[b][a]){
                    if(!explicitly_given && next[b]>=0)throw invalid_argument("seed has pinched frontier");
                    next[b]=a;++nboundary;
                }
            }
        }
        for(int x=0;x<old;++x)if(!base.degree[x])throw invalid_argument("seed labels must be contiguous");
        if(explicitly_given){
            array<array<bool,61>,61> seen{};int total=0;
            for(const Ring& h:initial_holes)for(int j=0;j<int(h.size());++j){
                int a=h[j],b=h[(j+1)%h.size()];
                if(!g.dir[b][a]||g.dir[a][b]||seen[a][b])throw invalid_argument("incorrect seed boundary dart");
                seen[a][b]=true;++total;
            }
            if(nboundary!=total)throw invalid_argument("missing seed boundary dart");
        }else if(nboundary){
            Ring boundary;
            int a=0;while(next[a]<0)++a;
            int v=a;do{
                if(v<0||int(boundary.size())==nboundary)throw invalid_argument("seed boundary not a cycle");
                boundary.push_back(v);v=next[v];
            }while(v!=a);
            if(int(boundary.size())!=nboundary)throw invalid_argument("seed has multiple boundary cycles");
            initial_holes.push_back(std::move(boundary));
        }
        auto ref=code(0,1,16);
        for(int k=0;k<5;++k)for(int s:{1,-1})if(code(k,s,16)==ref)sym.emplace_back(k,s);
    }
    bool propagate(WordSets& d,const Holes& hs,int nv){
        array<int,61> holes{};
        for(auto &h:hs)for(int x:h)++holes[x];
        int quads=0,pents=0;array<int,61> pent_sectors{};
        if(global_counts)for(const Face& f:g.faces){
            quads+=f.v.size()==4;pents+=f.v.size()==5;
            if(f.v.size()==5)for(int v:f.v)++pent_sectors[v];
        }
        bool changed;
        do{
            changed=false;int cost=0,sealed_excess=0;
            if(!joint_parent.empty()){
                array<WordSet,16> supported{};
                for(auto &row:joint_parent){
                    bool match=true;
                    for(int i=0;i<16 && match;++i)match=d[i]&row[i];
                    if(match)for(int i=0;i<16;++i)supported[i]|=row[i];
                }
                if(!supported[0])return false;
                for(int i=0;i<16;++i)if(d[i]!=supported[i]){d[i]=supported[i];changed=true;}
            }
            for(int v=0;v<nv;++v){
                int n=g.degree[v];if(n+holes[v]>5 || (!holes[v]&&n<3))return false;
                array<unsigned char,5> a{};
                for(int j=0;j<n;++j){auto [fi,k]=inc[v][j];a[j]=corner_angles[d[fi]][k];}
                const auto &z=star(a,n,holes[v]);
                cost+=z.defect;if(cost>720)return false;
                if(global_counts && !holes[v])sealed_excess+=z.defect-12*pent_sectors[v];
                for(int j=0;j<n;++j){
                    auto [fi,k]=inc[v][j];auto r=retain[d[fi]][k][z.angle[j]];
                    if(!r)return false;
                    if(r!=d[fi]){d[fi]=r;changed=true;}
                }
            }
            if(!h82_growth_z::propagate(g,d,changed))return false;
            if(!h82_p_support::belts.empty() && !h82_p_support::possible(g,d))return false;
            if(global_counts){
                int pmax=(720-sealed_excess)/60;
                if(pents>pmax || nv>24+3*pmax || int(g.faces.size())+quads>44+4*pmax)return false;
            }
        }while(changed);
        return true;
    }
    function<void(const Holes&,int,const WordSets&)> child_hook;
    struct Particle {
        vector<Face> faces;
        Holes holes;
        WordSets words;
        int nv;
    };
    void stratified(const Holes &hs,const WordSets &d,int capacity,int run){
        vector<Particle> layer;
        layer.push_back({{},hs,d,old});
        long double wt=1,all_nodes=0,all_orbits=0;
        for(int depth=0;!layer.empty();++depth){
            vector<Particle> next;
            unsigned long long generated=0,terminal=0;
            long double leaf_orbits=0;
            child_hook=[&](const Holes& gaps,int nv,const WordSets& dom){
                ++generated;
                int pick=generated<=capacity?generated-1:uniform_int_distribution<unsigned long long>(0,generated-1)(rng);
                if(pick<capacity){
                    Particle part{vector<Face>(g.faces.begin()+16,g.faces.end()),gaps,dom,nv};
                    if(int(next.size())==pick)next.emplace_back(std::move(part));else next[pick]=std::move(part);
                }
            };
            for(auto &s:layer){
                for(auto &f:s.faces){g.push(f.v,f.word,f.mask);add_inc(g.faces.size()-1);}
                if(next_edge(s.holes).first<0){++terminal;leaf_orbits+=(long double)stabilizer()/sym.size();}
                else visit(s.holes,s.nv,s.words);
                while(g.faces.size()>16)g.pop();
            }
            all_nodes+=wt*layer.size();all_orbits+=wt*leaf_orbits;
            cout<<run<<','<<depth<<','<<layer.size()<<','<<generated<<','<<terminal<<','<<wt<<','<<all_nodes<<','<<all_orbits<<'\n';
            if(!next.empty())wt*=static_cast<long double>(generated)/next.size();
            layer=std::move(next);child_hook={};
        }
    }
    pair<int,int> next_edge(const Holes& hs)const{
        int hi=-1,pos=-1;tuple<int,int,int,int> best{-1,0,0,0};
        for(int i=0;i<int(hs.size());++i)for(int j=0;j<int(hs[i].size());++j){
            int x=hs[i][j],y=hs[i][(j+1)%hs[i].size()];if(x>=old && y>=old)continue;
            auto priority=make_tuple(max(x<old?g.degree[x]:0,y<old?g.degree[y]:0),min(x<old?g.degree[x]:0,y<old?g.degree[y]:0),g.degree[x]+g.degree[y],-int(hs[i].size()));
            if(priority>best){best=priority;hi=i;pos=j;}
        }
        return {hi,pos};
    }
    int remaining_faces_lower_bound(const Holes& hs)const{
        // Each exposed edge incident with an old vertex needs a second-layer
        // panel. A new panel is contained in one current complementary disk.
        // It can cover at most one edge of each existing facet. If the disk
        // perimeter exceeds five, it cannot cover five boundary edges: that
        // would use the entire boundary of a pentagon and close that disk.
        int needed=0,required_sectors=0;
        array<int,61> occurrences{};
        for(const auto& h:hs){
            int edges=0,most=0;uint64_t distinct=0;
            array<int,100> per_facet{};
            for(int j=0;j<int(h.size());++j){
                int a=h[j],b=h[(j+1)%h.size()];
                distinct|=uint64_t(1)<<a;
                if(a<old)++occurrences[a];
                if(a>=old && b>=old)continue;
                ++edges;
                int face=(g.dir[b][a]-1)/8;
                most=max(most,++per_facet[face]);
            }
            int capacity=h.size()>5 && __builtin_popcountll(distinct)==int(h.size())?4:5;
            needed+=max(most,(edges+capacity-1)/capacity);
        }
        for(int v=0;v<old;++v)if(occurrences[v])
            required_sectors+=max(occurrences[v],3-g.degree[v]);
        return max(needed,(required_sectors+4)/5);
    }
    void visit(const Holes& hs,int nv,WordSets &dom){
        if(nodes==limit){aborted=true;return;} ++nodes;
        if(sampling)work+=path_weight;
        int depth=g.faces.size()-16;
        if(shard_count>1 && depth==int(split_depth) && prefixes++%shard_count!=shard_id)return;
        ++levels.at(depth);
        auto [hi,j]=next_edge(hs);
        if(hi<0){
            if(shard_id && depth<int(split_depth))return;
            if(!target_faces.empty() && g.faces.size()!=target_faces.size())throw logic_error("premature target closure");
            ++leaves;++layer_sizes.at(depth);if(!hs.empty())++open_leaves;
            if(sampling)orbit_estimate=path_weight*stabilizer()/sym.size();
            if(auto size=canonical_orbit_size()){++canonical_leaves;++canonical_size.at(depth);orbit_weight+=size;}
            return;
        }
        if(depth_limit<93 && depth+remaining_faces_lower_bound(hs)>depth_limit){
            ++size_pruned;return;
        }
        Ring h=hs[hi];rotate(h.begin(),h.begin()+j,h.end());int r=h.size();
        Holes rest=hs;rest.erase(rest.begin()+hi);
        struct Child{Holes holes;WordSets d;Ring vertices;int nv;uint64_t mask;};
        Child selected;int accepted=0;

        // At a contact with the current hole, the new polygon leaves two rim
        // occurrences, minus one for each adjacent consumed old boundary edge.
        // All other occurrences at that vertex survive, also on pinched holes.
        array<unsigned char,61> rim_occ{};
        for(const auto& ring:hs) for(int x:ring) ++rim_occ[x];
        unsigned char local[61][6][3]{};
        auto contact=[&](int rindex,int m,int consumed){
            if(rindex<0)return true;
            int x=h[rindex];auto &state=local[x][m][consumed];
            if(!state){
                int n=g.degree[x],nh=rim_occ[x]+1-consumed;
                if(n>=5 || n+1+nh>5 || (!nh && n+1<3)) state=1;
                else{
                    array<unsigned char,5> a{};
                    for(int j=0;j<n;++j){auto [f,q]=inc[x][j];a[j]=corner_angles[dom[f]][q];}
                    a[n]=corner_angles[arity_domain[m]][0];
                    state=1+(star(a,n+1,nh).defect<1000);
                }
            }
            return state==2;
        };
        auto pattern=[&](auto &&self,int m,Ring &idx,int start,int fresh)->void{
            if(aborted)return;
            if(int(idx.size())<m){
                int x=idx.back(),p=idx[idx.size()-2];
                bool previous=p>=0 && x>=0 && (p+1)%r==x;
                bool gap=contact(x,m,previous),edge=contact(x,m,previous+1);
                if(gap && nv+fresh<60){idx.push_back(-1);self(self,m,idx,start,fresh+1);idx.pop_back();}
                for(int t=start;t<r&&!aborted;++t){
                    if(!(x>=0 && t==x+1 ? edge : gap)) continue;
                    if(g.degree[h[t]]>=5)continue;
                    idx.push_back(t);self(self,m,idx,t+1,fresh);idx.pop_back();
                }
                return;
            }
            int z=idx.back(),p=idx[idx.size()-2];bool closes=z==r-1;
            if(!contact(0,m,1+closes) || !contact(z,m,closes+(p>=0 && z>=0 && p+1==z)))return;
            Ring v;uint64_t mask=0;int next=nv;
            for(int k:idx){int x=k<0?next++:h[k];if(g.degree[x]>=5)return;mask|=uint64_t(1)<<x;v.push_back(x);}
            if(__builtin_popcountll(mask)!=m||!matches_target(v,nv)||!g.intersects(v,mask))return;
            Holes gaps=rest;
            for(int s=0;s<m;++s)if(idx[s]>=0){
                int t=(s+1)%m;while(idx[t]<0)t=(t+1)%m;
                Ring gap{v[s]};int p=idx[s];while(p!=idx[t]){p=(p+1)%r;gap.push_back(h[p]);}
                for(p=(t+m-1)%m;p!=s;p=(p+m-1)%m)gap.push_back(v[p]);
                if(gap.size()>2)gaps.push_back(std::move(gap));
            }
            WordSets d=dom;int fi=g.faces.size();d[fi]=arity_domain[m];int placeholder=__builtin_ctz(d[fi]);
            g.push(v,placeholder,mask);add_inc(fi);
            if(!propagate(d,gaps,next))++dead;
            else if(gram && !grams(d))++gram_reject;
            else if(child_hook)child_hook(gaps,next,d);
            else if(!sampling)visit(gaps,next,d);
            else if(uniform_int_distribution<int>(1,++accepted)(rng)==1)
                selected={gaps,d,v,next,mask};
            g.pop();
        };
        for(int m:{3,4,5}){if(!contact(0,m,1)&&!contact(0,m,2))continue;Ring idx{0,1};pattern(pattern,m,idx,2,0);if(aborted)break;}
        if(sampling && accepted){
            path_weight*=accepted;
            int fi=g.faces.size();g.push(selected.vertices,__builtin_ctz(arity_domain[selected.vertices.size()]),selected.mask);
            add_inc(fi);visit(selected.holes,selected.nv,selected.d);g.pop();
        }
    }
};
void load_neighborhood_tables(){
    if(const char* z=getenv("H82_Z_TABLE"))h82_growth_z::load(z);
    if(const char* p=getenv("H82_P_TABLE"))h82_p_support::init(p);
}
int main(int argc,char**argv){
    if(argc==2 && (string(argv[1])=="--batch" || string(argv[1])=="--batch-shards")){
        tables();load_neighborhood_tables();
        string shape,masks,seedpath,rowpath;uint64_t nodes;int depth;
        while(cin>>shape>>masks>>nodes>>depth>>seedpath>>rowpath){
            setenv("H82_SEED_FILE",seedpath.c_str(),1);setenv("H82_FIRST_ROWS",rowpath.c_str(),1);
            Grow s;WordSets d{};Holes hs;s.seed(shape,masks,d,hs);
            if(string(argv[1])=="--batch-shards"){
                if(!(cin>>s.shard_id>>s.shard_count>>s.split_depth) || !s.shard_count || s.shard_id>=s.shard_count)
                    throw invalid_argument("invalid prefix shard");
            }
            s.limit=nodes;s.depth_limit=depth;s.global_counts=true;s.gram=true;
            if(s.propagate(d,hs,s.old)&&s.grams(d))s.visit(hs,s.old,d);
            cout<<"nodes="<<s.nodes<<" leaves="<<s.leaves<<" open="<<s.open_leaves
                <<" group="<<s.sym.size()<<" gram_rejected="<<s.gram_reject<<" canonical="<<s.canonical_leaves
                <<" orbit_weight="<<s.orbit_weight<<" prefixes="<<s.prefixes
                <<" minimum_orbits="<<max(s.canonical_leaves,(s.leaves+s.sym.size()-1)/s.sym.size())
                <<" size_pruned="<<s.size_pruned<<" cutoffs="<<s.cutoffs<<" limited="<<s.aborted<<endl;
        }
        return 0;
    }
    if(argc<4||argc>6)return 2;
    tables();load_neighborhood_tables();Grow s;WordSets d{};Holes hs;s.seed(argv[1],argv[2],d,hs);s.load_target();
    s.global_counts=getenv("H82_GLOBAL_COUNTS")!=nullptr;s.limit=stoull(argv[3]);if(argc>=5)s.depth_limit=stoi(argv[4]);if(argc==6)s.gram=stoi(argv[5]);
    if(const char* cap=getenv("H82_PARTICLES")){
        if(!s.target_faces.empty())throw invalid_argument("particle sample cannot use target");
        int capacity=stoi(cap);if(capacity<1||capacity>500000)throw invalid_argument("particle count");
        int trials=getenv("H82_REPLICATES")?stoi(getenv("H82_REPLICATES")):1;
        unsigned long seed=getenv("H82_RNG_SEED")?stoul(getenv("H82_RNG_SEED")):348;
        cout<<"run,depth,sample,children,leaves,weight,cumulative_nodes,cumulative_orbits\n"<<setprecision(13);
        if(!s.propagate(d,hs,s.old)|| (s.gram&&!s.grams(d)))return 3;
        s.limit=UINT64_MAX;
        for(int run=0;run<trials;++run){s.rng.seed(seed+run);s.stratified(hs,d,capacity,run);}
        return 0;
    }
    if(const char* sample=getenv("H82_SAMPLES")){
        if(!s.target_faces.empty())throw invalid_argument("sampling and target replay conflict");
        s.sampling=true;
        if(const char* seed=getenv("H82_RNG_SEED"))s.rng.seed(stoull(seed));
        if(!s.propagate(d,hs,s.old)|| (s.gram&&!s.grams(d)))return 3;
        cout<<"trial,nodes_estimate,orbit_estimate,terminal_depth\n"<<setprecision(14);
        for(int n=0;n<stoi(sample);++n){
            s.work=0;s.orbit_estimate=0;s.path_weight=1;s.nodes=0;
            s.visit(hs,s.old,d);
            cout<<n<<','<<s.work<<','<<s.orbit_estimate<<','<<s.nodes-1<<'\n';
        }
        return 0;
    }
    auto start=chrono::steady_clock::now();if(s.propagate(d,hs,s.old) && (!s.gram || s.grams(d)))s.visit(hs,s.old,d);
    double elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cout<<"nodes="<<s.nodes<<" rejected="<<s.dead<<" leaves="<<s.leaves<<" open="<<s.open_leaves<<" group="<<s.sym.size()<<" gram_rejected="<<s.gram_reject<<" canonical="<<s.canonical_leaves<<" minimum_orbits="<<max(s.canonical_leaves,(s.leaves+s.sym.size()-1)/s.sym.size())<<" size_pruned="<<s.size_pruned<<" cutoffs="<<s.cutoffs<<" limited="<<s.aborted<<" elapsed="<<elapsed<<'\n';
    for(int i=0;i<int(s.levels.size())&&s.levels[i];++i)cout<<i<<' '<<s.levels[i]<<' '<<s.layer_sizes[i]<<' '<<s.canonical_size[i]<<'\n';
}
