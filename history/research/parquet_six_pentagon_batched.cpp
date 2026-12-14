// All inventory masks in a batch concern the same order and trapezoid total.
// Each mask bit retains the original per-inventory root domains, face counts,
// allowed partial and closed angular stars, and multiplicity bounds.
#define PARQUET_CAP_LIBRARY
#include "parquet_small_z_3355_cap_census.cpp"
#include <random>
#include <iomanip>

int family(const Word& w){
    if(w.n==3)return 0;
    if(w.n==5)return 4;
    if(w.a[0]==4)return 1;
    return w.a[0]==w.a[2]?2:3;
}
int angle_weight(int a){return array<int,4>{1,6,36,216}.at(a-3);}

using Mask=uint64_t;
struct CollarMasks {
    vector<Mask> members;
    unordered_map<uint64_t,Mask> corner;
    void load(istream& in,const Domain& dom){
        size_t count;in>>count;members.resize(count);
        for(auto &m:members)in>>m;
        if(int((count+63)/64)!=dom.blocks)throw runtime_error("collar membership count");
        for(const auto &item:dom.ids){
            Mask m=0;
            for(size_t j=0;j<item.second.size();++j)
                for(auto b=item.second[j];b;b&=b-1)m|=members[64*j+__builtin_ctzll(b)];
            corner[item.first]=m;
        }
    }
    Mask check(const Graph& g,int index,const Domain& dom,Mask alive)const{
        const Face& f=g.faces[index];const auto &w=words[f.word];
        int n=w.n,off=0;
        if(n==4)while(w.a[off]!=6 || w.a[(off+1)%4]!=6)++off;
        array<const Bits*,5> choices{};
        for(int k=0;k<n;++k){
            int j=(off+k)%n,x=f.v[j],p=f.v[(j+n-1)%n],q=f.v[(j+1)%n];
            int start=p,pre=1,suf=1;
            while(p!=q && g.dir[x][p]){
                int d=g.dir[x][p]-1;
                const Face& a=g.faces[d/8];int h=d%8,m=a.v.size();
                pre=10*pre+(n==5?words[a.word].a[h]:words[a.word].rot[h]);
                p=a.v[(h+m-1)%m];
            }
            bool done=p==q;
            if(!done){
                int factor=1,code=0;
                while(q!=start && g.dir[q][x]){
                    int d=g.dir[q][x]-1;
                    const Face& a=g.faces[d/8];int m=a.v.size(),h=(d%8+1)%m;
                    code+=factor*(n==5?words[a.word].a[h]:words[a.word].rot[h]);
                    factor*=10;q=a.v[(h+1)%m];
                }
                suf=factor+code;
            }
            uint64_t key=index_key(k,pre,suf,done);
            auto it=corner.find(key);
            if(it==corner.end() || !(alive&=it->second))return 0;
            choices[k]=&dom.ids.at(key);
        }
        // One oriented row must fit every exposed part of this collar for
        // the same inventory, including on partial disks.

        Mask supported=0;
        for(int b=0;b<dom.blocks;++b){
            auto mask=(*choices[0])[b];
            for(int k=1;k<n && mask;++k)mask&=(*choices[k])[b];
            while(mask){supported|=members[64*b+__builtin_ctzll(mask)];mask&=mask-1;}
            if((alive&supported)==alive)break;
        }
        return alive&supported;
    }
};
struct DepthState {
    Mask alive=0;
    array<uint8_t,5> counts{};
    array<uint8_t,61> boundary{};
    array<uint16_t,61> angle_counts{};
    array<uint8_t,256> occurrences{};
};
// Fixed-width sampling of a search tree, used only for cost estimates. At
// depth d the stored prefixes all have the same weight. Reservoir sampling
// selects up to width children uniformly without replacement, then raises
// their common weight to preserve the observed total. Conditional expectation
// preserves the true contribution of each prefix at each subsequent depth.
void sample_cost(Search &e,array<DepthState,122>& states,int trials,int width,uint64_t seed){
    struct Prefix { vector<Face> faces; vector<Ring> holes; int used; DepthState state; };
    mt19937_64 rng(seed);
    for(int trial=0;trial<trials;++trial){
        while(e.graph.faces.size()>1)e.graph.pop();
        vector<Prefix> frontier{{e.graph.faces,{{0,3,2,1}},0,states[1]}};
        double weight=1,nodes=0;
        uint64_t measured=0;
        while(!frontier.empty()){
            nodes+=weight*frontier.size();
            measured+=frontier.size();
            vector<Prefix> next;uint64_t count=0;
            e.sample_child=[&](const vector<Ring>&holes,int used){
                ++count;
                if(count<=uint64_t(width)){next.push_back({e.graph.faces,holes,used,states.at(e.graph.faces.size())});return;}
                auto index=uniform_int_distribution<uint64_t>(0,count-1)(rng);
                if(index<uint64_t(width))next[index]={e.graph.faces,holes,used,states.at(e.graph.faces.size())};
            };
            for(const Prefix &p:frontier){
                while(e.graph.faces.size()>1)e.graph.pop();
                for(size_t f=1;f<p.faces.size();++f){
                    const auto &a=p.faces[f];e.graph.push(a.v,a.word,a.mask);
                }
                states.at(p.faces.size())=p.state;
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
    if(argc!=4 && argc!=7)throw invalid_argument("domain node_limit maps [trials width seed]");
    ifstream in(argv[1]);ofstream out(argv[3]);out.exceptions(ios::failbit|ios::badbit);
    int nwords;in>>nwords;words.resize(nwords);
    for(auto& w:words){in>>w.n;for(int i=0;i<w.n;++i)in>>w.a[i];}
    for(auto& w:words)for(int j=0;j<w.n;++j)for(int k=0;k<nwords;++k){
        if(words[k].n!=w.n)continue;
        bool same=true;for(int i=0;i<w.n;++i)same&=words[k].a[i]==w.a[(j+i)%w.n];
        if(same)w.rot[j]=k;
    }
    zdom.load(in,4);pdom.load(in,5);
    int nh;in>>nh;for(auto& v:hinge)v={1,0};
    while(nh--){int key,lo,hi;in>>key>>lo>>hi;hinge[key]={lo,hi};}
    int n,group_size;in>>n>>group_size;
    if(group_size<1 || group_size>64 || n<4 || n>42)throw invalid_argument("batch size/order");
    CollarMasks zm,pm;zm.load(in,zdom);pm.load(in,pdom);
    array<array<Mask,121>,5> enough{},exact{};
    array<Mask,121> can_extend{};
    array<Mask,1296> partial{};
    array<int,2048> ids{};int type_count=0;
    array<array<Mask,61>,256> cap{};
    vector<array<int,5>> goals(group_size);
    for(int i=0;i<group_size;++i){
        Mask bit=Mask(1)<<i;
        for(int f=0;f<5;++f){
            int t;in>>t;goals[i][f]=t;exact[f].at(t)|=bit;
            for(int j=0;j<=t;++j)enough[f][j]|=bit;
        }
        int total=0;for(int t:goals[i])total+=t;
        for(int j=0;j<total;++j)can_extend.at(j)|=bit;
        int number;in>>number;
        if(!number)throw invalid_argument("explicit star upper bounds required");
        for(int row=0;row<number;++row){
            int limit,m;in>>limit>>m;Ring s(m);
            for(auto& a:s)in>>a;
            int first=1;for(int a:s)first=4*first+a-3;
            int id=ids.at(first);
            if(!id){id=++type_count;if(id>=256)throw logic_error("too many stars");}
            for(int flip=0;flip<2;++flip){
                for(int h=0;h<m;++h){int k=1;for(int j=0;j<m;++j)k=4*k+s[(j+h)%m]-3;
                    if(ids.at(k) && ids[k]!=id)throw logic_error("star orbit collision");
                    ids[k]=id;}
                reverse(s.begin(),s.end());
            }
            for(int k=1;k<=limit;++k)cap[id].at(k)|=bit;
            for(int mask=0;mask<(1<<m)-1;++mask){
                int sum=0;for(int j=0;j<m;++j)if(mask&(1<<j))sum+=angle_weight(s[j]);
                partial.at(sum)|=bit;
            }
        }
    }
    int z=goals[0][3];for(const auto& g:goals)if(g[3]!=z)throw invalid_argument("mixed trapezoid totals");
    if(!in)throw runtime_error("invalid batch input");
    Mask all=group_size==64?UINT64_MAX:(Mask(1)<<group_size)-1;
    array<DepthState,122> states{};states[0].alive=all;
    Search e;e.original=1;e.start_vertices=4;e.target=n-4;e.mode=5;e.limit=stoull(argv[2]);
    e.graph.index_contacts();e.fast_growth=true;e.early_contacts=true;e.star_gram=true;
    e.graph.signed_normals=true;e.graph.oriented_axes=true;e.disk_charge=true;e.charge_filter=true;
    e.graph.total_trapezoids=z;e.rim_order_after=0;
    int root_word=-1;for(int i=0;i<nwords;++i)
        if(words[i].n==4 && words[i].a[0]==6 && words[i].a[1]==6)root_word=i;
    e.allow_word=[&](int word){
        const auto &s=states.at(e.graph.faces.size());int f=family(words[word]);
        return (s.alive&enough[f][s.counts[f]+1])!=0;
    };
    e.allow_patch=[&](Mask touched,bool open){
        size_t size=e.graph.faces.size();auto& s=states.at(size);
        s=states[size-1];const auto& f=e.graph.faces.back();int kind=family(words[f.word]),m=f.v.size();
        ++s.counts[kind];s.alive&=enough[kind][s.counts[kind]];
        if(open)s.alive&=can_extend.at(size);
        else for(int k=0;k<5;++k)s.alive&=exact[k][s.counts[k]];
        if(!s.alive)return false;
        for(int j=0;j<m;++j){
            int v=f.v[j],left=f.v[(j+m-1)%m],right=f.v[(j+1)%m];
            s.angle_counts[v]+=angle_weight(words[f.word].a[j]);
            int missing=int(s.boundary[v])+(e.graph.dir[v][left]?-1:1)+(e.graph.dir[right][v]?-1:1);
            if(missing<0)throw logic_error("boundary degree");s.boundary[v]=missing;
            if(missing){s.alive&=partial.at(s.angle_counts[v]);}
            else{
                int code=1,d=int(8*(size-1)+j);
                for(int h=0;h<e.graph.degree[v];++h){
                    const auto& g=e.graph.faces[d/8];int at=d%8;
                    code=4*code+words[g.word].a[at]-3;
                    d=e.graph.dir[v][g.v[(at+g.v.size()-1)%g.v.size()]]-1;
                }
                int id=ids.at(code);if(!id)return false;
                s.alive&=cap[id][++s.occurrences[id]];
            }
            if(!s.alive)return false;
        }
        for(int i=int(size)-1;i>=0;--i){
            const auto& g=e.graph.faces[i];if(!(g.mask&touched))continue;
            int k=family(words[g.word]);
            if(k==3)s.alive=zm.check(e.graph,i,zdom,s.alive);
            if(k==4)s.alive=pm.check(e.graph,i,pdom,s.alive);
            if(!s.alive)return false;
        }
        return true;
    };
    e.graph.push({0,1,2,3},root_word,15);
    uint64_t accepted=0;
    e.on_closed=[&](){
        auto& s=states[e.graph.faces.size()];
        if(__builtin_popcountll(s.alive)!=1)throw logic_error("terminal inventory multiplicity");
        ++accepted;for(auto& f:e.graph.faces){out<<f.word;for(auto v:f.v)out<<','<<v;out<<' ';}
        out<<'\n';
    };
    bool root_possible=e.allow_patch(15,true);
    if(argc==7){
        int trials=stoi(argv[4]),width=stoi(argv[5]);
        if(trials<1 || width<1 || e.limit)throw invalid_argument("sampling dimensions");
        e.on_closed=[](){};
        if(root_possible)sample_cost(e,states,trials,width,stoull(argv[6]));
        else for(int j=0;j<trials;++j)cout<<j<<" 0 0\n";
        return 0;
    }
    if(root_possible)e.run({{0,3,2,1}},0);
    out.close();cout<<e.nodes<<' '<<accepted<<' '<<(e.exceeded?"limited":"exhausted")<<'\n';
}
