// Enumerate the disk catalogue by adding a face along a proper boundary arc.
// Compare vertices, incident face angles and every face cyclic order up to mirror.
// Usage: join-library largest_weight largest_vertex_count output_directory
#define main az345_old_disk_main
#include "parquet_az345_disk.cpp"
#undef main
#include <filesystem>
#include <iomanip>

namespace join_library {
struct Rim {
    vector<int> v;
    explicit Rim(const Graph &g) {
        array<int,61> next; next.fill(-1);
        int first=-1;
        for(const auto &f:g.faces) {
            for(size_t j=0;j<f.v.size();++j) {
                int a=f.v[j],b=f.v[(j+1)%f.v.size()];
                if(!g.dir[b][a]) {
                    if(next[a]!=-1)throw logic_error("two outgoing rim darts");
                    next[a]=b;
                    if(first<0)first=a;
                }
            }
        }
        if(first<0)throw logic_error("missing rim");
        int x=first;
        do {
            if(x<0 || v.size()>=61)throw logic_error("invalid rim");
            v.push_back(x);
            x=next[x];
        } while(x!=first);
    }
};

// A flag on an oriented boundary edge completely determines a traversal.
// Choose only flags minimizing the cyclic degree/angle-sum word; on ties,
// compare the complete map strings. No probabilistic equality test is used.
string canonical(const Graph &g,const Rim &boundary) {
    const auto &rim=boundary.v;
    int r=rim.size();
    vector<int> signature(r);
    for(int i=0;i<r;++i)signature[i]=512*g.degree[rim[i]]+g.sum[rim[i]];
    vector<pair<int,int>> flags;
    for(int i=0;i<r;++i)for(int s:{1,-1}) {
        int order=0;
        if(!flags.empty()){
            auto [p,t]=flags.front();
            for(int j=0;j<r;++j) {
                int x=signature[(i+s*j+r)%r],y=signature[(p+t*j+r)%r];
                if(x!=y){order=x<y?-1:1;break;}
            }
        }
        if(order>0)continue;
        if(order<0)flags.clear();
        flags.emplace_back(i,s);
    }
    string best;
    for(auto [i,s]:flags) {
        int a=rim[i],b=rim[(i+s+r)%r];
        int dart=(s==1?g.dir[a][b]:g.dir[b][a])-1;
        vector<pair<int,int>> queue{{dart/8,(dart%8+(s<0))%g.faces[dart/8].v.size()}};
        vector<bool> seen(g.faces.size());seen[dart/8]=true;
        array<int,61> labels;labels.fill(-1);int next=0;
        string code;
        for(size_t q=0;q<queue.size();++q) {
            auto [f,p]=queue[q];const auto &face=g.faces[f];int m=face.v.size();
            code.push_back(char(m));
            for(int j=0;j<m;++j){
                int k=(p+s*j+m)%m,x=face.v[k],y=face.v[(k+s+m)%m];
                if(labels[x]==-1)labels[x]=next++;
                code.push_back(char(8*labels[x]+words[face.word].a[k]));
                int d=(s==1?g.dir[y][x]:g.dir[x][y])-1;
                if(d<0 || seen[d/8])continue;
                int other=d/8,offset=(d%8+(s<0))%g.faces[other].v.size();
                seen[other]=true;queue.emplace_back(other,offset);
            }
        }
        if(queue.size()!=g.faces.size())throw logic_error("disconnected face dual");
        if(best.empty() || code<best)best=std::move(code);
    }
    return best;
}

int load(const string &code,Graph &g,const map<Ring,int> &word_id){
    int n=0;
    for(size_t i=0;i<code.size();) {
        int m=static_cast<unsigned char>(code[i++]);Ring vs(m),angles(m);uint64_t mask=0;
        for(int j=0;j<m;++j){int c=static_cast<unsigned char>(code[i++]);vs[j]=c/8;angles[j]=c%8;n=max(n,vs[j]+1);mask|=uint64_t(1)<<vs[j];}
        g.push(vs,word_id.at(angles),mask);
    }
    return n;
}

void write_disk(ostream &out,const string &code){
    for(size_t i=0;i<code.size();) {
        if(i)out<<' ';
        int m=static_cast<unsigned char>(code[i++]);
        for(int j=0;j<m;++j) {
            int c=static_cast<unsigned char>(code[i++]);
            if(j)out<<',';
            out<<c/8<<'/'<<c%8;
        }
    }
    out<<'\n';
}

struct Stats {
    uint64_t alignments=0,proper=0,capacity=0,duplicates=0,angular=0,length=0,geometric=0;
};

void extend(const string &base,int m,int max_vertices,unordered_set<string> &catalogue,
            Stats &counts,const map<Ring,int>&word_id) {
    Graph g;
    int n=load(base,g,word_id);
    Rim old(g);int r=old.v.size();
    for(int k=1;k<min(r,m);++k) {
        int fresh=m-k-1,R=r+m-2*k;
        if(n+fresh>max_vertices || R<3)continue;
        for(int start=0;start<r;++start) {
            Ring vs;uint64_t mask=0;
            for(int j=k;j>=0;--j)vs.push_back(old.v[(start+j)%r]);
            for(int j=0;j<fresh;++j)vs.push_back(n+j);
            for(int x:vs)mask|=uint64_t(1)<<x;
            bool proper=g.intersects(vs,mask);
            for(size_t wi=0;wi<words.size();++wi) {
                if(words[wi].n!=m)continue;
                ++counts.alignments;
                if(!proper)continue;
                ++counts.proper;
                bool fits=true;
                for(int j=0;j<m;++j) {
                    int x=vs[j],d=g.degree[x]+1;
                    int missing=(j>0 && j<k)?0:max(1,3-d);
                    if((!missing && d<3) || d+missing>5 ||
                       g.sum[x]+angle(words[wi].a[j])+60*missing>=360){fits=false;break;}
                }
                if(!fits)continue;
                ++counts.capacity;
                g.push(vs,wi,mask);
                string code=canonical(g,Rim(g));
                if(catalogue.count(code))++counts.duplicates;
                else{
                    for(int f=int(g.faces.size())-1;f>=0;--f) {
                        const auto &face=g.faces[f];
                        if((face.mask&mask) && species[face.word]==0 && !g.collar(f)){fits=false;break;}
                    }
                    if(!fits)++counts.angular;
                    else if(!g.lengths_possible())++counts.length;
                    else if(!az345_partial_gram::possible(g,mask) || !g.directions_possible())++counts.geometric;
                    else catalogue.insert(std::move(code));
                }
                g.pop();
            }
        }
    }
}

int execute(int max_weight,int max_vertices,const filesystem::path &directory) {
    if(max_weight<1 || max_weight>16 || max_vertices<3 || max_vertices>30)
        throw invalid_argument("supported weights 1..16; vertex bound 3..30");
    if(directory!="-")filesystem::create_directories(directory);
    load_words();load_collars();
    map<Ring,int> ids;
    for(size_t w=0;w<words.size();++w)ids[{words[w].a.begin(),words[w].a.begin()+words[w].n}]=w;
    vector<unordered_set<string>> catalogues(max_weight+1);
    for(int w=1;w<=max_weight;++w){
        auto start=chrono::steady_clock::now();auto &out=catalogues[w];Stats stats;
        for(int sw:seed_word) {
            int m=words[sw].n;if(m-2!=w || m>max_vertices)continue;
            Ring v(m);iota(v.begin(),v.end(),0);Graph g;
            g.push(v,sw,(uint64_t(1)<<m)-1);
            out.insert(canonical(g,Rim(g)));
        }
        for(int m=3;m<=5;++m)if(w>m-2) {
            for(const auto &base:catalogues[w-m+2])extend(base,m,max_vertices,out,stats,ids);
        }
        ostringstream stem;stem<<'w'<<setw(2)<<setfill('0')<<w<<".disks";
        if(directory!="-"){
            auto target=directory/stem.str(),temporary=target;temporary+=".tmp";
            if(filesystem::exists(target))throw runtime_error("refusing to replace "+target.string());
            ofstream file(temporary);file.exceptions(ios::badbit|ios::failbit);
            for(auto &code:out)write_disk(file,code);
            file.close();filesystem::rename(temporary,target);
        }
        map<int,uint64_t> by_vertices;
        for(const string &code:out){
            int n=0;
            for(size_t i=0;i<code.size();){
                int m=static_cast<unsigned char>(code[i++]);
                for(int j=0;j<m;++j)n=max(n,1+static_cast<unsigned char>(code[i++])/8);
            }
            by_vertices[n]++;
        }
        double elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();
        cout<<"weight="<<w<<" disks="<<out.size()<<" alignments="<<stats.alignments
            <<" proper="<<stats.proper<<" capacity="<<stats.capacity<<" already_seen="<<stats.duplicates
            <<" z_cut="<<stats.angular<<" length_cut="<<stats.length<<" gram_cut="<<stats.geometric<<" seconds="<<elapsed;
        for(auto [n,count]:by_vertices)cout<<" n"<<n<<"="<<count;
        cout<<endl;
        if(w>=4)unordered_set<string>().swap(catalogues[w-3]);
    }
    return 0;
}
}
#ifndef AZ345_JOIN_LIBRARY_SUPPORT
int main(int argc,char **argv){
    try{
        if(argc!=4)throw invalid_argument("usage: join-library max_weight max_vertices new_output_directory");
        return join_library::execute(stoi(argv[1]),stoi(argv[2]),argv[3]);
    }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}

#endif
