// Exact-inventory sphere-map census using the project's polyhedral disk peeler.
// Input domains describe all allowed oriented collars at every P and every Z.
// The single marked Z is the entire initial patch. Thus coincidences around
// that face are included automatically by the boundary-contact enumeration.
#define PARQUET_CAP_LIBRARY
#include "parquet_small_z_3355_cap_census.cpp"
#include <iomanip>
#include <random>

int family(const Word &w) {
    if (w.n==3) return 0;
    if (w.n==5) return 4;
    if (w.a[0]==4) return 1;
    return w.a[0]==w.a[2] ? 2 : 3;
}

// For an open vertex its present angles, even in disconnected fans, must
// occur as a proper submultiset of a permitted full star. At a closed vertex
// also test the cyclic order and count its occurrence in the entire patch.
struct VertexStars {
    array<bool,1296> partial{};
    array<int,2048> cyclic{};
    vector<int> caps;
    static int weight(int a){return array<int,4>{1,6,36,216}[a-3];}
    void add(Ring angles,int cap){
        int id=caps.size()+1;
        caps.push_back(cap);
        int n=angles.size(),all=(1<<n)-1;
        for(int mask=0;mask<all;++mask){
            int s=0;
            for(int j=0;j<n;++j)if(mask&(1<<j))s+=weight(angles[j]);
            partial[s]=true;
        }
        for(int flip=0;flip<2;++flip){
            for(int i=0;i<n;++i){
                int k=1;
                for(int j=0;j<n;++j)k=4*k+angles[(i+j)%n]-3;
                cyclic[k]=id;
            }
            reverse(angles.begin(),angles.end());
        }
    }
    bool possible(const Graph &g)const{
        if(caps.empty())return true;
        array<int,61> sums{},dart{};
        uint64_t seen=0,boundary=0;
        for(size_t i=0;i<g.faces.size();++i){
            const auto &f=g.faces[i];int m=f.v.size();
            seen|=f.mask;
            for(int j=0;j<m;++j){
                int x=f.v[j],y=f.v[(j+1)%m];
                sums[x]+=weight(words[f.word].a[j]);
                dart[x]=int(8*i+j);
                if(!g.dir[y][x])boundary|=(uint64_t(1)<<x)|(uint64_t(1)<<y);
            }
        }
        for(uint64_t mask=boundary;mask;mask&=mask-1)
            if(!partial[sums[__builtin_ctzll(mask)]])return false;
        array<int,256> counts{};
        for(uint64_t mask=seen&~boundary;mask;mask&=mask-1){
            int x=__builtin_ctzll(mask),d=dart[x],code=1;
            for(int j=0;j<g.degree[x];++j){
                const auto &f=g.faces[d/8];int k=d%8;
                code=4*code+words[f.word].a[k]-3;
                d=g.dir[x][f.v[(k+f.v.size()-1)%f.v.size()]]-1;
            }
            int id=cyclic[code];
            if(!id || ++counts.at(id)>caps.at(id-1))return false;
        }
        return true;
    }
};

// With a physical control, keep only extensions which embed in it with this
// same oriented flag. For a connected patch, transport across shared sides
// fixes every face permutation and vertex image.
bool embeds_control(const Graph &g,const Graph &model,int root) {
    if(model.faces.empty()) return true;
    vector<pair<int,int>> face_images(g.faces.size(),{-1,-1});
    array<int,61> vertex_image,preimage;
    vertex_image.fill(-1);preimage.fill(-1);
    face_images[0]={root/8,root%8};
    vector<int> todo{0};
    for(size_t pos=0;pos<todo.size();++pos){
        int f=todo[pos];const Face &current=g.faces[f];
        auto [h,j]=face_images[f];const Face &other=model.faces[h];
        int n=current.v.size();
        if(n!=int(other.v.size()))return false;
        for(int i=0;i<n;++i){
            int k=(j+i)%n,a=current.v[i],b=current.v[(i+1)%n],x=other.v[k],y=other.v[(k+1)%n];
            if(words[current.word].a[i]!=words[other.word].a[k])return false;
            if((vertex_image[a]!=-1 && vertex_image[a]!=x)||(preimage[x]!=-1 && preimage[x]!=a))return false;
            vertex_image[a]=x;preimage[x]=a;
            int adjacent=g.dir[b][a]-1;
            if(adjacent<0)continue;
            int peer=model.dir[y][x]-1;
            if(peer<0)return false;
            int next=adjacent/8,den=model.faces[peer/8].v.size();
            pair<int,int> image{peer/8,(peer%8-adjacent%8+den)%den};
            if(face_images[next].first<0){face_images[next]=image;todo.push_back(next);}
            else if(face_images[next]!=image)return false;
        }
    }
    return todo.size()==g.faces.size();
}

// Fixed-width sampling of a search tree, used only for cost estimates. At
// depth d the stored prefixes all have the same weight. Reservoir sampling
// selects up to width children uniformly without replacement, then raises
// their common weight to preserve the observed total. Conditional expectation
// preserves the true contribution of each prefix at each subsequent depth.
void sample_cost(Search &e,int trials,int width,uint64_t seed){
    struct Prefix { vector<Face> faces; vector<Ring> holes; int used; };
    mt19937_64 rng(seed);
    for(int trial=0;trial<trials;++trial){
        while(e.graph.faces.size()>1)e.graph.pop();
        vector<Prefix> frontier{{e.graph.faces,{{0,3,2,1}},0}};
        double weight=1,nodes=0;
        uint64_t measured=0;
        while(!frontier.empty()){
            nodes+=weight*frontier.size();
            measured+=frontier.size();
            vector<Prefix> next;uint64_t count=0;
            e.sample_child=[&](const vector<Ring>&holes,int used){
                ++count;
                if(count<=uint64_t(width)){next.push_back({e.graph.faces,holes,used});return;}
                auto index=uniform_int_distribution<uint64_t>(0,count-1)(rng);
                if(index<uint64_t(width))next[index]={e.graph.faces,holes,used};
            };
            for(const Prefix &p:frontier){
                while(e.graph.faces.size()>1)e.graph.pop();
                for(size_t f=1;f<p.faces.size();++f){
                    const auto &a=p.faces[f];e.graph.push(a.v,a.word,a.mask);
                }
                e.run(p.holes,p.used);
            }
            if(!next.empty())weight*=double(count)/next.size();
            frontier=std::move(next);
        }
        cout<<setprecision(17)<<trial<<' '<<nodes<<' '<<measured<<endl;
    }
    e.sample_child=nullptr;
}

int main(int argc,char **argv){
    if(argc!=5 && argc!=8)throw invalid_argument("domains inventory limit output [trials width seed]");
    ifstream domain(argv[1]),input(argv[2]);ofstream maps(argv[4]);
    maps.exceptions(ios::badbit|ios::failbit);
    int n; domain>>n;words.resize(n);
    for(auto &w:words){domain>>w.n;for(int j=0;j<w.n;++j)domain>>w.a[j];}
    int root_word=-1;
    for(auto &w:words)for(int j=0;j<w.n;++j)for(int k=0;k<n;++k){
        if(words[k].n!=w.n)continue;
        bool same=true;
        for(int i=0;i<w.n;++i)same&=words[k].a[i]==w.a[(j+i)%w.n];
        if(same)w.rot[j]=k;
    }
    for(int k=0;k<n;++k)if(words[k].n==4 && words[k].a[0]==6 && words[k].a[1]==6)root_word=k;
    zdom.load(domain,4);pdom.load(domain,5);
    int nh;domain>>nh;for(auto &v:hinge)v={1,0};
    while(nh--){int key,lo,hi;domain>>key>>lo>>hi;hinge[key]={lo,hi};}
    VertexStars stars;int count;domain>>count;
    for(int i=0;i<count;++i){
        int cap,m;domain>>cap>>m;Ring angles(m);for(int &a:angles)domain>>a;
        stars.add(angles,cap);
    }
    int order;array<int,5> goal;input>>order;
    for(auto &v:goal)input>>v;
    Graph model;int controls,root=-1;input>>controls;
    for(int f=0;f<controls;++f){
        int w;input>>w;Ring v(words.at(w).n);uint64_t mask=0;
        for(int &x:v){input>>x;mask|=uint64_t(1)<<x;}
        model.push(v,w,mask);
        if(root<0 && family(words[w])==3)
            for(int j=0;j<4;++j)if(words[w].rot[j]==root_word)root=8*f+j;
    }
    if(!input || !domain || root_word<0 || (controls && root<0))throw runtime_error("invalid input");
    if(!goal[3] || order<4 || order>60)throw invalid_argument("wrong inventory or order");
    Search e;e.original=1;e.start_vertices=4;e.target=order-4;e.mode=5;e.limit=stoull(argv[3]);
    e.graph.push({0,1,2,3},root_word,15);
    e.graph.index_contacts();e.fast_growth=true;e.early_contacts=true;e.star_gram=true;
    e.graph.signed_normals=true;e.graph.oriented_axes=true;e.disk_charge=true;e.charge_filter=true;
    e.graph.total_trapezoids=goal[3];
    e.rim_order_after=0;
    e.allow_word=[&](int word){
        int kind=family(words[word]),remaining=goal[kind];
        if(!remaining)return false;
        for(const Face &f:e.graph.faces)if(family(words[f.word])==kind && --remaining==0)return false;
        return true;
    };
    int face_goal=0;for(auto v:goal)face_goal+=v;
    e.allow_patch=[&](uint64_t mask,bool open){
        if(!stars.possible(e.graph) || !embeds_control(e.graph,model,root))return false;
        return open ? int(e.graph.faces.size())<face_goal : int(e.graph.faces.size())==face_goal;
    };
    uint64_t accepted=0;
    e.on_closed=[&](){
        ++accepted;
        for(const auto &f:e.graph.faces){
            maps<<f.word;for(auto v:f.v)maps<<','<<v;maps<<' ';
        }
        maps<<'\n';
    };
    if(argc==8){
        int trials=stoi(argv[5]),width=stoi(argv[6]);
        if(trials<1 || width<1 || e.limit || controls)throw invalid_argument("invalid runtime sample");
        e.on_closed=[](){};
        sample_cost(e,trials,width,stoull(argv[7]));
        return 0;
    }
    e.run({{0,3,2,1}},0);
    maps.close();
    cout<<e.nodes<<' '<<accepted<<' '<<(e.exceeded?"limited":"exhausted")<<'\n';
}
