// Every real assignment survives each link projection and each intersection.
namespace narrow {
using namespace std;
#include "dyadic.hpp"
bool compatible_signs(Star &){return true;}
struct Entry { int w; I edge[5]; bool ok; I out[5]; };
static Entry memo[1<<16];
static bool started=false;
static string chars[max_words];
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
    return true;
}
}
