// Exact residual area and incidence test. A forgetting map on the free
// commutative monoid of polygons. No chamber metrics or catalogue needed.
#include <memory>
namespace completion {
using Word=uint64_t;
struct Entry { Word any, pent; };
constexpr int R=64;
struct Table {
    Entry rec[241][4][R]{};
    Table(){rec[0][0][0].any=1;}
};
int quad[M],par[M],edge[256];
Table *which[M];
int signature(int a,int b){
    if(a>b)swap(a,b);
    if(a==3 && b==3)return 1;
    if(a==4 && b==4)return 2;
    if(a==4 && b==5)return 4;
    if(a==5 && b==5)return 8;
    if(a==4 && b==8)return 16;
    if(a==4 && b==10)return 32;
    return 0;
}
void initialize(){
    for(int i=0;i<256;i++)edge[i]=signature(i>>4,i%16);
    vector<int> order;
    for(int u=0;u<nt;u++){
        order.push_back(u);
        assert(T[u].A>0 && T[u].A%3==0);
        for(int j=0;j<T[u].m;j++){
            quad[u]+=T[u].k[j]==4;
            par[u]^=edge[T[u].e[j]];
        }
    }
    sort(order.begin(),order.end(),[](int a,int b){return prior[a]>prior[b];});
    auto t=make_unique<Table>();
    vector<int> reps;
    for(int i=0;i<nt;i++){
        int u=order[i],a=T[u].A/3;
        bool unique=true;
        for(int v:reps) if(T[v].A==T[u].A && fives[v]==fives[u] && quad[v]==quad[u]
                    && par[v]==par[u] && (T[u].m==5)==(T[v].m==5)){unique=false;break;}
        if(unique){
            reps.push_back(u);
            for(int l=a;l<=240;l++)for(int r=0;r<4;r++)for(int h=0;h<R;h++){
                auto &to=t->rec[l][r][h];
                auto from=t->rec[l-a][(r+4-quad[u])%4][h^par[u]];
                to.any|=from.any<<fives[u];
                to.pent|=(T[u].m==5?from.any:from.pent)<<fives[u];
            }
        }
        if(i+1==nt||prior[order[i+1]]!=prior[u]){
            auto *snapshot=new Table(*t);
            for(int j=i;j>=0&&prior[order[j]]==prior[u];j--)which[order[j]]=snapshot;
        }
    }
}
struct Need {
    int a,f,r,h,require;
    Table *t;
    Need(int left,int missing,int n4,int parity,int p):
      a(left/3),f(missing),r((4-n4%4)%4),h(parity),require(!p),t(which[id[0]]){}
    bool test(int u=-1) const {
        int b=a,g=f,m=r,c=h;bool need=require;
        if(u>=0){
            b-=T[u].A/3; g-=fives[u]; m=(m+4-quad[u])%4; c^=par[u];
            need=need&&T[u].m!=5;
        }
        if(b<0||g<0)return false;
        const auto &q=t->rec[b][m][c];
        return ((need?q.pent:q.any)>>g)&1;
    }
};
}
