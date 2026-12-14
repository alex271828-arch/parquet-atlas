// Construct a full collar on the H82 rim. Every search success records the
// full map. An unsuccessful bounded search contributes no exclusion.
// Build with c++ -O3 -std=c++17. Arguments are the T/Q shape CSV, the
// first-layer length table, the per-typing collar budget, and switches
// for simultaneous lengths, mandatory zips, and optional Gram checks.
// H82_COLLAR_CERT selects the uncompressed JSON-lines witness destination.
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"
#include <iomanip>
#include "parquet_c5_h82_outer_collar_zips.hpp"

namespace collar {
using h82::Layer;
struct Block { int pos, nold, word; };
struct Witness { vector<Block> blocks; Ring junction_wedges; Ring rim; Layer first{}; bool positive=false; string patch; };
struct Search {
    Graph g;
    Ring boundary, start, rim;
    vector<vector<Block>> options;
    vector<Block> chosen;
    Ring wedges;
    int nv=0; int inspected=0; int budget; bool zip=false; int zip_count=0;
    bool metric;
    int grams=0;
    explicit Search(int limit, bool test,bool use_zips,int gram): budget(limit), zip(use_zips), metric(test), grams(gram) {}
    int at(int i) const { return rim[i % rim.size()]; }
    bool closes(int v, int a, int b=0, bool extra=false) const {
        int d=g.degree[v]+1+(b!=0)+extra;
        int s=g.sum[v]+a+b+60*extra;
        // Largest angle is at most 120. With one/two base sectors we
        // enumerate the actual old maximum as well.
        return d>=3 && d<=5 && s<360 && 2*max({a,b,start[v]})<s;
    }
    bool build(const Layer &layer) {
        h82::build(g, layer);
        // Apply the established interior support obstruction before extending:
        // consecutive triangular panels cannot both have forced trivalent tips.
        unsigned tips=0;
        for(int i=0;i<5;++i) {
            const auto &face=g.faces[i+1].v;
            if(face.size()==3 && g.sum[face.back()]==300)tips|=1u<<i;
        }
        if(tips & ((tips<<1)|(tips>>4))) return false;
        if(zip && zips::apply(g,zip_count)!="open")return false;
        start.assign(61,0);array<int,61> next{};
        for(const auto &f:g.faces){int m=f.v.size();for(int i=0;i<m;++i){
            int a=f.v[i],b=f.v[(i+1)%m];
            nv=max(nv,a+1);start[a]=max(start[a],angle(words[f.word].a[i]));
            if(!g.dir[b][a]){next[b]=a+1;}
        }}
        int first=0;while(!next[first])++first;
        int x=first;do{boundary.push_back(x);x=next[x]-1;}while(x!=first);
        return true;
    }
    bool construction(Witness &out) {
        const int n=chosen.size();
        if(n<3)return false;
        // Tip(corner,end) nodes in a cyclic chain. Left and right are
        // identified when the panel has one fresh vertex or the junction
        // contains no wedge. Preserve every other vertex as new.
        Ring parent(2*n);iota(parent.begin(),parent.end(),0);
        auto root=[&](int a){while(parent[a]!=a)a=parent[a];return a;};
        auto join=[&](int a,int b){parent[root(a)]=root(b);};
        for(int b=0;b<n;++b){const auto&e=chosen[b];if(words[e.word].n==e.nold+2)join(2*b,2*b+1);
            if(!wedges[b])join((2*b+2*n-1)%(2*n),2*b);}
        Ring ids(2*n,-1);int vcount=nv;
        for(int i=0;i<2*n;++i){int j=root(i);if(ids[j]<0)ids[j]=vcount++;ids[i]=ids[j];}
        size_t before=g.faces.size();
        auto append=[&](const Ring &f,int wi){
            uint64_t mask=0;for(int v:f)mask|=uint64_t(1)<<v;
            if((size_t)__builtin_popcountll(mask)!=f.size() || !g.intersects(f,mask))return false;
            g.push(f,wi,mask);return true;
        };
        bool ok=true;
        for(int i=0;i<n && ok;++i){
            const auto &b=chosen[i];int k=b.nold,upper=words[b.word].n-k-1;
            Ring f;for(int j=0;j<=k;++j)f.push_back(at(b.pos+j));
            f.push_back(ids[2*i+1]);for(int j=2;j<upper;++j)f.push_back(vcount++);
            if(upper>1)f.push_back(ids[2*i]);
            if(vcount>61)throw runtime_error("vertex bound");
            ok=append(f,b.word);
            if(ok && wedges[i]==1)ok=append({at(b.pos),ids[2*i],ids[(2*i+2*n-1)%(2*n)]},seed_word[4]);
            if(ok && wedges[i]==2){
                if(vcount==61){ok=false;break;}
                ok=append({at(b.pos),ids[2*i],vcount++,ids[(2*i+2*n-1)%(2*n)]},h82::wedge_word[1]);
            }
        }
        if(ok){
            int nouter=0;
            array<int,61> outnext;outnext.fill(-1);
            for(const auto &f:g.faces)for(size_t j=0;j<f.v.size();++j){
                int a=f.v[j],b=f.v[(j+1)%f.v.size()];
                if(!g.dir[b][a]){if(a<nv || b<nv || outnext[a]>=0){ok=false;break;} outnext[a]=b;++nouter;}
            }
            if(nouter<3)ok=false;
            if(ok) {int a=nv;while(outnext[a]<0)++a;const int s=a;int count=0;do{++count;a=outnext[a];}while(a!=s && a>=0 && count<=nouter);ok=a==s && count==nouter;}
            for(int v=nv;v<vcount && ok;++v){
                int missing=max(0,3-g.degree[v]);
                if(g.sum[v]+60*missing>=360 || g.degree[v]>5)ok=false;
            }
        }
        if(ok && grams>=1)ok=az345_partial_gram::possible(g,UINT64_MAX) && g.directions_possible();
        if(ok && grams>=2)for(size_t i=0;i<g.faces.size() && ok;++i)
            if(species[g.faces[i].word]==0 && !g.collar(i))ok=false;
        az345_metric::Vec l;
        if(ok && metric){
            FaceData data(g);
            try { ok=g.lengths_possible() && az345_metric::solve_lengths(data.vertices,data.angles,vcount,l); }
            catch(const az345_metric::Limit&){ok=false;}
        }
        if(ok){
            out.blocks=chosen; out.junction_wedges=wedges; out.rim=rim; out.positive=metric;
            ostringstream data;
            data<<"\"zips\":"<<zip_count<<",\"faces\":[";
            for(size_t i=0;i<g.faces.size();++i){
                if(i)data<<','; data<<"[[";
                const auto &f=g.faces[i];
                for(size_t j=0;j<f.v.size();++j){if(j)data<<',';data<<f.v[j];}
                data<<"],[";
                for(size_t j=0;j<f.v.size();++j){if(j)data<<',';data<<words[f.word].a[j];}
                data<<"]]";
            }
            data<<"],\"lengths\":[";bool comma=false;
            if(metric)for(int a=0;a<vcount;++a)for(int b=a+1;b<vcount;++b){
                if(!g.dir[a][b]&&!g.dir[b][a])continue;
                auto x=l[az345_metric::pair_id(a,b,vcount)];
                if(comma)data<<',';comma=true;
                data<<'['<<a<<','<<b<<','<<x.p<<','<<x.q<<','<<x.d<<']';
            }
            data<<']';out.patch=data.str();
        }
        while(g.faces.size()>before)g.pop();
        return ok;
    }
    bool solve(const Layer &layer,Witness &out) {
        if(!build(layer))return false;
        if(!h82::length_possible(layer))return false;
        // At sum 240 or more, two new sectors would reach 360. Whenever
        // possible place a single panel across such vertices, with all other
        // rim vertices as junctions. At 300 an identification is compulsory.
        int r=boundary.size(),off=-1;
        for(int i=0;i<r;++i){
            if(g.sum[boundary[i]]>=300)return false;
            if(g.sum[boundary[i]]<240)off=i;
        }
        if(off<0)return false;
        rim=boundary;rotate(rim.begin(),rim.begin()+off,rim.end());
        for(int p=0;p<r;){
            int k=1;while(p+k<r && g.sum[at(p+k)]>=240)++k;
            if(k>3)return false;
            options.emplace_back();
            auto &o=options.back();
            for(size_t w=0;w<words.size();++w){int m=words[w].n;if(m<k+2)continue;
                bool fit=true;for(int j=1;j<k;++j)if(!closes(at(p+j),angle(words[w].a[j])))fit=false;
                if(!fit)continue;
                // Favor two new ends, acute base ends.
                o.push_back({p,k,(int)w});
            }
            sort(o.begin(),o.end(),[&](Block a,Block b){
                auto score=[&](Block b){auto w=words[b.word];return make_tuple(abs(w.n-(k+3)),angle(w.a[0])+angle(w.a[k]),b.word);};return score(a)<score(b);});
            if(o.empty())return false;
            p+=k;
        }
        chosen.resize(options.size());wedges.assign(options.size(),0);
        auto junction = [&](int i,auto &&visit){
            int prev=(i+chosen.size()-1)%chosen.size();
            const auto &l=chosen[prev],&rr=chosen[i];int v=at(rr.pos);
            int a=angle(words[l.word].a[l.nold]),b=angle(words[rr.word].a[0]);
            for(int w : {0,2,1})if(closes(v,a,b,w!=0)){
                wedges[i]=w;if(visit())return true;
            }
            return false;
        };
        auto search=[&](auto&& self,size_t i)->bool{
            if(inspected>=budget)return false;
            if(i==chosen.size())return junction(0,[&]{++inspected;return construction(out);});
            for(auto &b:options[i]){
                chosen[i]=b;
                auto next=[&]{return self(self,i+1);};
                if(i==0?next():junction(i,next))return true;
                if(inspected>=budget)return false;
            }
            return false;
        };
        bool ok=search(search,0);if(ok)out.first=layer;return ok;
    }
};
}
int main(int argc,char**argv){
    using namespace collar;
    if(argc<3 || argc>7){cerr<<"outer-collar shapes.csv length-table [attempts-per-typing] [metric 0/1] [zip 0/1] [gram 0/1/2]\n";return 2;}
    ifstream rows(argv[1]),bin(argv[2],ios::binary);
    if(!rows || !bin.read(reinterpret_cast<char*>(h82::lengths.data()),h82::lengths.size()))return 2;
    const int limit=argc>=4?stoi(argv[3]):2;
    const bool metric=argc>=5 && stoi(argv[4]);
    const bool use_zips=argc>=6 && stoi(argv[5]);
    const int grams=argc>=7?stoi(argv[6]):0;
    const uint64_t max_trials=getenv("H82_COLLAR_TYPINGS")?stoull(getenv("H82_COLLAR_TYPINGS")):UINT64_MAX;
    load_words();if(grams>=2)load_collars();
    ofstream cert; if(const char* path=getenv("H82_COLLAR_CERT")){cert.open(path);if(!cert)throw runtime_error("certificate path");}
    h82::wedge_word={h82::word_id({3,3,3}),h82::word_id({3,6,3,6}),h82::word_id({3,3,6,6}),h82::word_id({3,6,6,3})};
    h82::panel_z=h82::word_id({3,3,6,6});
    string line;getline(rows,line);int patches=0,good=0;uint64_t trials=0;
    cout<<"cyclic_triples,witness,first_corners,new_faces\n";
    while(getline(rows,line)){
        auto end=line.find(',');string tag=line.substr(0,end);
        if(stoi(line.substr(line.rfind(',')+1))==0)continue;
        istringstream is(tag);Layer coarse;for(int &c:coarse){string s;is>>s;c=(s[0]=='Q')*4+(s[1]=='Q')*2+(s[2]=='Q');}
        Layer typed;Witness out;uint64_t tt=0;
        auto next=[&](auto &&self,int j)->bool{
            if(tt>=max_trials)return false;
            if(j==5){if(!h82::length_possible(typed))return false; ++tt;collar::Search run(limit,metric,use_zips,grams);return run.solve(typed,out);}
            int p=coarse[j],start=(p&4)?16:0;
            for(int a:{0,1,2,3})if(bool(a)==bool(p&2))
                for(int b:{0,1,2,3})if(bool(b)==bool(p&1)){
                    typed[j]=start+4*a+b;if(self(self,j+1))return true;
                }
            return false;
        };
        bool ok=next(next,0);
        if(ok && cert.is_open()) cert<<"{\"shape\":\""<<tag<<"\","<<out.patch<<"}\n";
        trials+=tt;good+=ok;++patches;cout<<tag<<','<<ok<<',';
        if(ok){for(auto c:out.first)cout<<hex<<setw(2)<<setfill('0')<<c;cout<<dec<<',';
            for(size_t i=0;i<out.blocks.size();++i){auto b=out.blocks[i];if(i)cout<<' ';cout<<out.rim[b.pos]<<':'<<b.nold<<':'<<b.word<<':'<<out.junction_wedges[i];}}
        else cout<<',';
        cout<<'\n';
        if(patches%250==0)cerr<<patches<<'/'<<good<<" trials="<<trials<<'\n';
    }
    cerr<<"tested="<<patches<<" witnesses="<<good<<" typings="<<trials<<'\n';
}
