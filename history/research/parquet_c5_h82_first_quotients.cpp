// Enumerate the possible first-rim identifications for fixed H82 corner words.
// Read the 15-slot rows emitted by parquet_c5_h82_branch_first_rows.cpp.
// Output one restricted-growth word per quotient with the supporting typing.
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"
using Slots = array<int,15>;

struct Quotients {
    struct Part { int degree=0, sum=0; uint64_t members=0; };
    Graph base;
    Ring rim, sealed, assignment;
    array<uint64_t,61> forbidden{};
    array<Part,32> parts{};
    Slots slots;
    string shape;
    explicit Quotients(const string &name,const Slots &s): slots(s),shape(name) {
        h82::Layer row;
        for(int i=0;i<5;++i)row[i]=16*(s[3*i]!=0)+4*s[3*i+1]+s[3*i+2];
        h82::build(base,row);
        array<int,61> next{};next.fill(-1);
        for(const auto &f:base.faces)for(size_t j=0;j<f.v.size();++j){
            int a=f.v[j],b=f.v[(j+1)%f.v.size()];if(!base.dir[b][a])next[b]=a;
        }
        int start=0;while(next[start]<0)++start;
        int p=start;do {rim.push_back(p);p=next[p];}while(p!=start);
        assignment.resize(rim.size());
        for(int x:rim)for(int y:rim)if(x!=y && !can_merge(x,y))forbidden[x]|=uint64_t(1)<<y;
    }
    static bool adjacent(const Face &f,int a,int b){
        for(size_t i=0;i<f.v.size();++i)if(f.v[i]==a){
            return f.v[(i+1)%f.v.size()]==b || f.v[(i+f.v.size()-1)%f.v.size()]==b;
        }
        return false;
    }
    bool can_merge(int x,int y) const {
        auto bx=uint64_t(1)<<x,by=uint64_t(1)<<y;
        for(auto &f:base.faces)if(f.mask&bx){
            if(f.mask&by)return false;
            for(auto &h:base.faces)if(h.mask&by){
                auto common=f.mask&h.mask;
                if(!common)continue;
                if(common&(common-1))return false;
                int t=__builtin_ctzll(common);
                if(!adjacent(f,x,t)||!adjacent(h,y,t))return false;
            }
        }return true;
    }
    void verify(int groups){
        // Each identification cuts the outer disk into gap cycles. When an
        // incoming corner reaches its block, follow the preceding occurrence
        // cyclically in that block. Two-dart regions are paired old edges.
        const int r=rim.size();array<int,32> last{},prev{},gaps{};last.fill(-1);
        for(int i=0;i<r;++i)last[assignment[i]]=i;
        for(int i=0;i<r;++i){int g=assignment[i];prev[i]=last[g];last[g]=i;}
        unsigned visited=0;
        for(int i=0;i<r;++i)if(!(visited>>i&1)){
            unsigned vertices=0;int len=0,p=i;
            do {int v=assignment[p];if(vertices>>v&1)return;vertices|=1u<<v;visited|=1u<<p;++len;p=prev[(p+1)%r];}while(p!=i);
            if(len==1)return;
            if(len>2)for(int k=0;k<groups;++k)if(vertices>>k&1)++gaps[k];
        }
        int cost=60;
        for(int g=0;g<groups;++g){
            auto part=parts[g];int d=part.degree,s=part.sum,k=gaps[g];
            if(d+k>5||s+60*k>=360||(!k && d<3))return;
            int least=least_defect[s][d][k];if(least>=1000)return;cost+=least;
        }
        if(cost>720)return;
        array<int,61> id{};iota(id.begin(),id.end(),0);
        for(int j=0;j<r;++j)id[rim[j]]=5+assignment[j];
        Graph g;
        for(auto &face:base.faces){
            Ring v;uint64_t mask=0;for(int x:face.v){v.push_back(id[x]);mask|=uint64_t(1)<<id[x];}
            if(__builtin_popcountll(mask)!=int(v.size())||!g.intersects(v,mask))return;
            g.push(v,face.word,mask);
        }
        if(!g.lengths_possible() || !az345_partial_gram::possible(g,UINT64_MAX) || !g.directions_possible())return;
        cout<<shape<<' ';for(int q:slots)cout<<q;cout<<' ';for(int p:assignment)cout<<char('a'+p);cout<<'\n';
    }
    // Active blocks are those that can recur without crossing an earlier chord.
    void enumerate(int i,int groups,unsigned active){
        if(i==int(rim.size())){verify(groups);return;}
        int x=rim[i];unsigned options=active|(1u<<groups);
        while(options){int j=__builtin_ctz(options);options&=options-1;auto saved=parts[j];
            if((saved.members&forbidden[x]) || saved.degree+base.degree[x]>5 || saved.sum+base.sum[x]>=360)continue;
            parts[j]={saved.degree+base.degree[x],saved.sum+base.sum[x],saved.members|(uint64_t(1)<<x)};
            assignment[i]=j;unsigned available=(active&((1u<<j)-1))|(1u<<j);
            enumerate(i+1,groups+(j==groups),available);parts[j]=saved;
        }
    }
};
int main(){
    load_words();prepare_defect();h82::wedge_word={h82::word_id({3,3,3}),h82::word_id({3,6,3,6}),h82::word_id({3,3,6,6}),h82::word_id({3,6,6,3})};h82::panel_z=h82::wedge_word[2];
    string s;while(cin>>s){Slots row;for(int& x:row)if(!(cin>>x))return 2;Quotients q(s,row);q.enumerate(0,0,0);}
}
