// Every real assignment survives each link projection and each intersection.
namespace narrow {
using namespace std;
#include "dyadic.hpp"
bool compatible_signs(Star &){return true;}
struct Entry { int w; I edge[5]; bool ok; I out[5]; };
static Entry memo[1<<16];
static bool started=false;
static string chars[max_words];
#include "compare.hpp"
bool bounded(int w,int n,I *iv){
    uint64_t h=w;
    for(int i=0;i<n;i++){
        h=(h*239 + iv[i].l)*0x9e3779b97f4a7c15ULL;
        h=(h*239 + iv[i].u)*0x9e3779b97f4a7c15ULL;
    }
    auto &m=memo[h>>48];
    bool same=m.w==w+1;
    if(same)for(int i=0;i<n;i++)
        if(m.edge[i].l!=iv[i].l||m.edge[i].u!=iv[i].u){same=false;break;}
    if(!same){
        m.w=w+1;
        copy_n(iv,n,m.edge);
        m.ok=false;
        A side[5];
        for(int i=0;i<n;i++){side[i].c=iv[i];if(!side[i].tighten())return false;}
        if(!seven && !comp::bound(w,n,side))return false;
        Star t;
        t.w.resize(n);
        for(int j=0;j<(n==3?1:n);j++){
            for(int i=0;i<n;i++){
                t.w[i]=chars[w][(i+j)%n];
                t.a[i]=side[(i+j)%n];
            }
            if(!solve(t))return false;
            for(int i=0;i<n;i++)side[(i+j)%n]=t.a[i];
        }
        for(int i=0;i<n;i++)m.out[i]=side[i].c;
        m.ok=true;
    }
    if(m.ok)copy_n(m.out,n,iv);
    return m.ok;
}
int lo(Cells x){
    uint64_t a=x,b=x>>64;
    return a?__builtin_ctzll(a):64+__builtin_ctzll(b);
}
int hi(Cells x){
    uint64_t a=x,b=x>>64;
    return b?128-__builtin_clzll(b):64-__builtin_clzll(a);
}
// Necessary length conditions on an angular base, allowing all inverse operations.
namespace flex {
using namespace narrow;
// Propagate exact algebraic fold identifiers along 3- and 4-links.
static int compulsory[max_words],key[7],moves[max_words][512][4];
static void load(){
    ifstream f("pins");int n,k;
    if(!(f>>n>>k)||n!=star.size()||k>512)throw runtime_error("bad pins");
    for(int j=0;j<n;j++)f>>compulsory[j];
    for(int& i:key)f>>i;
    for(int j=0;j<n;j++)if(star[j].valence==4)
        for(int h=1;h<k;h++){
            int u,v;
            if(!(f>>u>>v)||u!=j||v!=h)throw runtime_error("missing pins");
            for(int& y:moves[j][h])if(!(f>>y))throw runtime_error("missing pin");
        }
}
bool exact(const ::State &s,int pin=-1,int value=0){
    int known[max_darts]={},queue[max_darts],size=0;
    auto put=[&](int d,int v){
        if(d<0||!v)return true;
        if(known[d])return known[d]==v;
        known[d]=v;queue[size++]=d;return true;
    };
    for(int d=0;d<s.dart_count;d++){
        if (marked && owner[d] < int(::root[root_family].size())) {
            int k=required_cut[root_family][owner[d]];
            if (k>=3 && !put(d,key[k])) return false;
        }
        if(!put(d,compulsory[word[d]]))return false;
        if(owner[d]==pin&&!put(d,value))return false;
    }
    while(size){
        int d=queue[--size],v=known[d],w=word[d];
        if(!put(s.twin[d],v))return false;
        if(star[w].valence==4){
            int *r=moves[w][v];
            if(r[0]<0)return false;
            for(int j=1;j<4;j++){
                d=next_d[d];
                if(!put(d,r[j]))return false;
            }
        }
    }
    return true;
}

static I model[7];
static bool initialized=false;
static int ty[max_words];
void init(){
    load();
    for(int k=3;k<=5;k++)model[k]=opp(ang[6],ang[k],ang[6].c).c;
    model[6]=opp(ang[6],ang[6],ang[5].c).c;
    for(int w=0;w<int(star.size());w++){
        auto x=chars[w];
        if(x=="33333")ty[w]=6;
        if(x=="3333")ty[w]=3;
        if(x=="3434"||x=="4343")ty[w]=4;
        if(x=="3535"||x=="5353")ty[w]=5;
        if(x.size()==3){
            sort(x.begin(),x.end());
            if(x=="355")ty[w]=1;
            if(x=="566")ty[w]=2;
        }
    }
    initialized=true;
}
struct Coeff {
    int a,b;
    int sign()const{
        int64_t u=2LL*a-b,v=b;
        if(u>=0&&v>=0)return (u||v);
        if(u<=0&&v<=0)return -1;
        return (u*u>5*v*v ? u>0 : v>0)?1:-1;
    }
    bool nz()const{return a||b;}
};
constexpr int LIMIT=10000000;
using Bits=unsigned __int128;
int low(Bits z){return (uint64_t)z?__builtin_ctzll(z):64+__builtin_ctzll(z>>64);}
struct Row {
    Coeff w[128]; Bits used;
    void clear(){used=0;}
    void put(int x,Coeff b){
        w[x]=b;
        if(b.nz())used|=Bits(1)<<x; else used&=~(Bits(1)<<x);
    }
    Coeff get(int x)const{return ((used>>x)&1)?w[x]:Coeff{0,0};}
    void add(int x,int a,int b=0){
        if (x<0) return;
        auto u=get(x);put(x,{u.a+a,u.b+b});
    }
    bool ok(Bits strict)const{
        if(!(strict&used))return true;
        int sign=0;
        for(Bits z=used;z;z&=z-1){
            int s=w[low(z)].sign();
            if(sign&&s!=sign)return true;
            sign=s;
        }
        return false;
    }
    bool eliminate(int x,const Row& other){
        auto u=other.w[x],v=w[x];
        for(Bits z=used|other.used;z;z&=z-1){
            int i=low(z);auto a=get(i),b=other.get(i);
            auto p=int64_t(u.a)*a.a+int64_t(u.b)*a.b-int64_t(v.a)*b.a-int64_t(v.b)*b.b;
            auto q=int64_t(u.a-u.b)*a.b+int64_t(u.b)*a.a-int64_t(v.a-v.b)*b.b-int64_t(v.b)*b.a;
            if (abs(p)>LIMIT||abs(q)>LIMIT)return false;
            put(i,{int(p),int(q)});
        }
        return true;
    }
};
static Row basis[128],row;
bool possible(const ::State &s,const ::Work &a,const I *iv,uint64_t allowed){
    if(!initialized)init();
    Bits strict=0,pivots=0;
    int n=0, types[max_vertices], cut[max_darts], edge[max_darts];
    for(int v=0;v<s.vertex_count;++v){
        int b=first_d[v],w=word[b],k=ty[w],end=b+star[w].valence;
        if(!(allowed>>v&1))k=0;
        if(k>=3)for(int d=b;d<end;d++)if(!cap(iv[d],model[k]).ok()){k=0;break;}
        types[v]=k;
        for(int d=b;d<end;d++)cut[d]=-1;
        if(k==6)for(int d=b;d<end;d++)cut[d]=n++;
        if(k==3){cut[b]=cut[b+2]=n++;cut[b+1]=cut[b+3]=n++;}
        if(k==4||k==5||k==1){
            for(int d=b;d<end;d++)if(::sector[word[d]]==60)cut[d]=n;
            n++;
        }
    }
    for(int d=0;d<s.dart_count;++d){
        int b=s.twin[d];
        if(b>=0&&b<d){edge[d]=edge[b];continue;}
        if(n>=128)return true;
        int k=types[owner[d]],l=b<0?6:types[owner[b]];
        strict|=Bits(1)<<n;
        edge[d]=n++;
    }
    bool overflow=false;
    auto insert=[&](){
        if(overflow)return true;
        if(!row.ok(strict))return false;
        while(row.used&pivots){
            int p=low(row.used&pivots);
            if(!row.eliminate(p,basis[p])){overflow=true;return true;}
            if(!row.ok(strict))return false;
        }
        if(!row.used)return true;
        int p=low(row.used);
        for(Bits z=pivots;z;z&=z-1){
            auto &q=basis[low(z)];
            if(!(q.used>>p&1))continue;
            if(!q.eliminate(p,row)){overflow=true;return true;}
            if(!q.ok(strict))return false;
        }
        basis[p].used=row.used;
        for(Bits z=row.used;z;z&=z-1)basis[p].w[low(z)]=row.w[low(z)];
        pivots|=Bits(1)<<p; return true;
    };
    auto pent=[&](int *e,int size){
        for(int i=0;i+3<size;i++){
            row.clear(); row.add(e[i],-1);row.add(e[i+3],1);
            row.add(e[i+1],0,-1);row.add(e[i+2],0,1);
            if(!insert())return false;
        }
        return true;
    };
    // A putative wheel contributes five side lengths. Their order
    // around the deleted P is their order around the restored tip.
    for(int v=0;v<s.vertex_count;v++)if(types[v]==6)
        if(!pent(cut+first_d[v],5))return false;
    for(int i=0;i<a.faces;i++){
        int start=a.head[i],d=start,m=0,e[6],k[6],z[6];
        bool open=false;
        do{
            e[m]=edge[d];k[m]=::sector[word[d]];z[m]=cut[d];m++;
            if(s.twin[d]<0){open=true;break;}
            d=next_d[s.twin[d]];
        }while(d!=start);
        if(k[0]==108){
            // The free edge entering the first known corner precedes
            // the path. Its outgoing edge is e[0]. The unseen gap
            // may contain another side, so never append this edge.
            if(open){
                if(m>=6)throw runtime_error("long pentagon path");
                for(int j=m;j>0;--j)e[j]=e[j-1];
                e[0]=edge[prev_d[start]];
                ++m;
            }
            if(!pent(e,m))return false;
            continue;
        }
        if(m<3)continue;
        if (seven) {
            if(open){
                // One remaining exterior turn of 60 forces a single 120
                // corner without a cut. An open R is equally forced.
                int remaining=360;
                for(int j=0;j<m;j++)remaining-=180-k[j];
                if(remaining!=60 && !(k[0]==90 && remaining==90))continue;
                if(m>=6)throw runtime_error("long arc");
                k[m]=180-remaining;e[m]=edge[prev_d[start]];z[m]=-1;m++;
            }
            for(int axis=0;axis<2;axis++){
                row.clear();
                int u=1,v=0;
                for(int j=0;j<m;j++){
                    int c=axis?v:u;
                    row.add(e[j],c);row.add(z[j],c);row.add(z[(j+1)%m],c);
                    int next=k[(j+1)%m];
                    if(next==90){int w=u;u=-v;v=w;}
                    else for(int step=0;step<120/next;step++){int w=u;u=-v;v=w+v;}
                }
                if(u!=1||v!=0)throw runtime_error("turn sum");
                if(!insert())return false;
            }
            continue;
        }
        if(open){
            if(m!=3)continue;
            k[3]=360-k[0]-k[1]-k[2];
            if(k[3]==60||k[3]==180)continue;
            e[3]=edge[prev_d[start]];z[3]=-1;m=4;
        }
        auto side=[&](int j,int c){
            j%=m;
            row.add(e[j],c);row.add(z[j],c);row.add(z[(j+1)%m],c);
        };
        if(m==3||k[0]==k[2]){
            for(int j=0;j<2;++j){
                row.clear();side(j,1);side(j+m-2,-1);if(!insert())return false;
            }
        }else{
            int j=0;
            while(j<4&&(k[j]!=60||k[(j+1)%4]!=60))j++;
            if(j==4)return true;
            row.clear();side(j+1,1);side(j+3,-1);if(!insert())return false;
            row.clear();side(j,1);side(j+1,-1);side(j+2,-1);if(!insert())return false;
        }
    }
    return true;
}
// For each possible clipping site, ask whether all its incident
// creases can have the forced values. A failure forbids that cut.
bool network(const ::State &s,I *iv,uint64_t dirty){
    for(int round=0;dirty && round<36;round++){
        uint64_t now=dirty;dirty=0;
        while(now){
            int v=__builtin_ctzll(now);
            now&=now-1;
            int d=first_d[v],w=word[d],n=star[w].valence;
            if(!bounded(w,n,iv+d))return false;
            for(int j=d;j<d+n;j++){
                int b=s.twin[j];if(b<0)continue;
                const I t=cap(iv[j],iv[b]);
                if(!t.ok())return false;
                if(t.l>iv[b].l+32 || t.u<iv[b].u-32)dirty|=1ULL<<owner[b];
                iv[b]=t;
            }
        }
    }
    return true;
}
uint64_t candidates(const ::State &s,I *iv){
    uint64_t ids=0;
    for(int v=0;v<s.vertex_count;++v){
        int b=first_d[v],w=word[b],k=ty[w],end=b+star[w].valence;
        if(k==1){
            for(int d=b;d<end;d++)if(::sector[word[d]]==108 && ::sector[word[next_d[d]]]==108){
                int h=s.twin[d];
                if(h<0||ty[word[h]]==1)ids|=uint64_t(1)<<v;
            }
        }
        if(k<3)continue;
        bool ok=true;
        for(int d=b;d<end;d++)if(!cap(iv[d],model[k]).ok()){ok=false;break;}
        if(ok)ids|=uint64_t(1)<<v;
    }
    return ids;
}
bool canB(const ::State &s,const ::Work &a,uint64_t yes){
    for(int i=0;i<a.faces;i++){
        int b=a.head[i],d=b,unclipped=0;
        if(::sector[word[b]]==108||::sector[word[b]]==90)continue;
        do{
            if(::sector[word[d]]==60 && !(yes>>owner[d]&1))unclipped++;
            d=next_d[s.twin[d]];
        }while(d!=b);
        if(unclipped<=1)return true;
    }
    return false;
}
int fuel;
bool trial(const ::State &s,const ::Work &a,I *iv,uint64_t allowed,int budget){
    if(!network(s,iv,(1ULL<<s.vertex_count)-1))return false;
    uint64_t active=allowed&candidates(s,iv);
    if((seven && !canB(s,a,active)) || !possible(s,a,iv,active))return false;
    if(!budget||--fuel<0)return true;
    Int width=S/1000000;
    int j=-1;
    for(int i=0;i<s.dart_count;i++)
        if(s.twin[i]>=0 && iv[i].u-iv[i].l>width &&
           (!a.count || (owner[i]<9 && ::star[word[i]].valence==4))){
            width=iv[i].u-iv[i].l;
            j=i;
        }
    if(j<0)return true;
    Int mid=iv[j].l+width/2;
    I cells[max_darts];
    copy_n(iv,s.dart_count,cells);
    cells[j].u=cells[s.twin[j]].u=mid;
    if(trial(s,a,cells,active,budget-1))return true;
    iv[j].l=iv[s.twin[j]].l=mid;
    return trial(s,a,iv,active,budget-1);
}
bool filter(const ::State &s,const ::Work &a,I *iv){
    if(!initialized)init();
    if(!exact(s))return false;
    uint64_t allowed=candidates(s,iv);
    if(a.count){
        if(!possible(s,a,iv,allowed))return false;
        // On every fourth vertex also try a bounded bisection of the
        // widest paired fold at a quadrivalent vertex among the first
        // nine. A surviving or unfinished cell keeps the whole branch.
        if(seven || s.vertex_count%4)return true;
        fuel=20;
        return trial(s,a,iv,allowed,10);
    }
    if (seven) {
        if(!network(s,iv,(1ULL<<s.vertex_count)-1))return false;
        allowed&=candidates(s,iv);
        if(!canB(s,a,allowed)||!possible(s,a,iv,allowed))return false;
    }
    fuel=500;
    return trial(s,a,iv,allowed,60);
}
}

bool valid(const ::State &s,::Work &a){
    if(!started){
        setup();
        for(int w=0;w<int(star.size());w++){
            int b=w;
            for(int j=0;j<star[w].valence;j++){
                b=star[b].left;
                int t=::sector[b];
                chars[w]+=(t==60?'3':t==90?'4':t==108?'5':'6');
            }
        }
        started=true;
    }
    I iv[max_darts];
    constexpr Int step=S/64, eps=S/(1<<18);
    for(int d=0;d<s.dart_count;d++){
        Cells x=a.cell[d];
        if(!x)return false;
        iv[d]=I(S-hi(x)*step,S-lo(x)*step);
    }
    if (marked) {
        if(!flex::initialized)flex::init();
        for(int v=0;v<int(::root[root_family].size());++v){
            int k=required_cut[root_family][v];
            if(k<3)continue;
            int b=first_d[v];
            for(int d=b;d<b+star[word[b]].valence;d++){
                iv[d]=cap(iv[d],flex::model[k]);
                if(!iv[d].ok())return false;
                int h=s.twin[d];
                if(h>=0)iv[h]=iv[d];
            }
        }
    }
    uint64_t dirty=(1ULL<<s.vertex_count)-1;
    for(int round=0;dirty && round<12;round++){
        uint64_t now=dirty;dirty=0;
        while(now){
            int v=__builtin_ctzll(now);
            now&=now-1;
            int d=first_d[v],w=word[d],n=star[w].valence;
            if(!bounded(w,n,iv+d))return false;
            for(int j=d;j<d+n;j++){
                int b=s.twin[j];if(b<0)continue;
                const I t=iv[j],prev=iv[b];
                if(t.l>=prev.l+eps || t.u<=prev.u-eps)dirty|=1ULL<<owner[b];
                iv[b]=t;
            }
        }
    }
    for(int d=0;d<s.dart_count;d++){
        int first=max<Int>(0,(S-iv[d].u-1)/step);
        int last=min<Int>(127,(S-iv[d].l)/step);
        a.cell[d]&=((~Cells(0))<<first)&((~Cells(0))>>(127-last));
        if(!a.cell[d])return false;
    }
    return flex::filter(s,a,iv);
}
}
