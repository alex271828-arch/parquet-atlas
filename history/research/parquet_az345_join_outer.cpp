// Exact all-boundary disk census for a polygon with a prescribed cyclic order.
// Counts candidate gluings modulo simultaneous dihedral symmetry and cap exchange.
#define main az345_disk_original_main
#include "parquet_az345_disk.cpp"
#undef main
#include <map>
#include <functional>
#include <iomanip>
using Topology = vector<unsigned>;
using MapList = vector<Topology>;
using Total = unsigned long long;
namespace outer {

int n;
int image(int g, int x) { return (g % n + (g < n ? x : n-x)) % n; }
int compose(int g,int h) { return image(g,image(h,0)) + ((g<n)!=(h<n) ? n : 0); }
int inverse(int g) {return g>=n?g:(n-g)%n;}
unsigned transform(int g,unsigned mask) {
    unsigned result=0;
    for(int v=0;v<n;++v) if(mask>>v&1) result|=1u<<image(g,v);
    return result;
}
map<pair<int,int>,MapList> subdivisions;
const MapList &dissect(int a,int b) {
    auto [it,inserted]=subdivisions.try_emplace({a,b});
    auto &result=it->second;if(!inserted)return result;
    if(b==a+1){result.push_back({});return result;}
    for(unsigned mid=1;mid<1u<<(b-a-1);++mid) {
        if(__builtin_popcount(mid)>3)continue;
        unsigned face=(1u<<a)|(mid<<(a+1))|(1u<<b);
        vector<int> v;for(int k=a;k<=b;++k)if(face>>k&1)v.push_back(k);
        MapList parts{{face}};
        for(size_t i=0;i+1<v.size();++i) {
            MapList stacked;
            for(const auto &next:dissect(v[i],v[i+1]))for(auto &old:parts){
                auto copy=old;copy.insert(copy.end(),next.begin(),next.end());
                stacked.push_back(move(copy));
            }
            parts=move(stacked);
        }
        for(auto &part:parts){sort(part.begin(),part.end());result.push_back(move(part));}
    }
    return result;
}
struct Tally{
    Total disks=0;
    vector<Total> fix;
    Tally():fix(2*n,0){}
    void add(const vector<int>& stabilizer){
        ++disks;
        vector<int> multiplicity(2*n,0);
        for(int g=0;g<2*n;++g)for(int h:stabilizer)
            ++multiplicity[compose(g,compose(h,inverse(g)))];
        for(int g=0;g<2*n;++g) {
            if(multiplicity[g]%stabilizer.size())throw logic_error("invalid conjugate count");
            fix[g]+=multiplicity[g]/stabilizer.size();
        }
    }
    void print(const char *stage)const{
        Total sum=0;for(int g=0;g<2*n;++g)sum+=fix[g]*fix[g]+fix[compose(g,g)];
        if(sum%(4*n))throw logic_error("invalid pair orbit count");
        cout<<stage<<" labelled="<<fix[0]<<" disk_orbits="<<disks
            <<" unordered_disk_pairs="<<disks*(disks+1)/2
            <<" alignment_orbits="<<sum/(4*n)<<"\n";
    }
};
struct Action{
    int g;
    vector<int> dest;
    vector<vector<int>> new_word;
};
void census(int size,ostream *emit) {
    n=size;load_words();load_collars();
    Tally all,angular,trimmed;
    size_t unlabelled_topologies=0;
    for(const auto &top:dissect(0,n-1)) {
        vector<int> stabilizer;
        bool minimal=true;
        for(int g=0;g<2*n;++g){
            Topology other;for(auto mask:top)other.push_back(transform(g,mask));
            sort(other.begin(),other.end());
            if(other<top){minimal=false;break;}
            if(other==top)stabilizer.push_back(g);
        }
        if(!minimal)continue;
        ++unlabelled_topologies;
        vector<Ring> vs(top.size());
        for(size_t i=0;i<top.size();++i)
            for(int v=0;v<n;++v)if(top[i]>>v&1)vs[i].push_back(v);
        vector<Action> actions;
        for(int g:stabilizer) {
            Action a{g,{},{}};
            for(size_t i=0;i<top.size();++i){
                int dest=lower_bound(top.begin(),top.end(),transform(g,top[i]))-top.begin();
                a.dest.push_back(dest);
                Ring transform_word(words.size(),-1);
                for(size_t w=0;w<words.size();++w){
                    if(words[w].n!=int(vs[i].size()))continue;
                    Ring mapped(vs[i].size());
                    for(size_t j=0;j<mapped.size();++j){
                        int pos=lower_bound(vs[dest].begin(),vs[dest].end(),image(g,vs[i][j]))-vs[dest].begin();
                        mapped[pos]=words[w].a[j];
                    }
                    for(size_t t=0;t<words.size();++t)
                        if(words[t].n==int(mapped.size()) && equal(mapped.begin(),mapped.end(),words[t].a.begin())){
                            transform_word[w]=t;break;
                        }
                    if(transform_word[w]<0)throw logic_error("missing word");
                }
                a.new_word.push_back(move(transform_word));
            }
            actions.push_back(move(a));
        }
        Ring labels(top.size()),other(top.size());
        function<void(size_t)> generate=[&](size_t i) {
            if(i<top.size()){
                for(size_t w=0;w<words.size();++w)if(words[w].n==int(vs[i].size())){
                    labels[i]=w;generate(i+1);
                }
                return;
            }
            Ring sym;
            for(const auto &a:actions){
                for(size_t j=0;j<labels.size();++j)other[a.dest[j]]=a.new_word[j][labels[j]];
                if(other<labels)return;
                if(other==labels)sym.push_back(a.g);
            }
            all.add(sym);
            Graph cap;
            for(size_t j=0;j<top.size();++j)cap.push(vs[j],labels[j],top[j]);
            for(int v=0;v<n;++v){
                int min_extra=max(1,3-cap.degree[v]);
                if(cap.degree[v]+min_extra>5||cap.sum[v]+60*min_extra>=360)return;
            }
            angular.add(sym);
            for(size_t j=0;j<top.size();++j)
                if(species[labels[j]]==0&&!cap.collar(j))return;
            if(!cap.lengths_possible()||!az345_partial_gram::possible(cap,(1ULL<<n)-1)||
               !cap.directions_possible())return;
            trimmed.add(sym);
            if(emit){
                for(size_t j=0;j<top.size();++j){
                    if(j)*emit<<' ';
                    for(size_t k=0;k<vs[j].size();++k){
                        if(k)*emit<<',';
                        *emit<<vs[j][k]<<'/'<<words[labels[j]].a[k];
                    }
                }
                *emit<<'\n';
            }
        };
        generate(0);
    }
    cout<<"n="<<n<<" topology_orbits="<<unlabelled_topologies<<"\n";
    all.print("all");angular.print("boundary");trimmed.print("disk-gram");
}
}
int main(int argc,char **argv){
    if(argc<2||argc>3)return 2;
    int size=stoi(argv[1]);
    if(size<3||size>10)return 2;
    ofstream dest;if(argc==3){ dest.open(argv[2]);if(!dest)return 2; }
    outer::census(size,argc==3?&dest:nullptr);
}
