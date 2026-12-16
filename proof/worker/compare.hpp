namespace comp {
constexpr int N=1024;
constexpr Int Q = S/N;
using Bound=array<I,5>;
static Bound none={one,one,one,one,one};
static vector<Bound> inc[max_words],dec[max_words];
inline bool apply(Bound& a,const Bound& b,int n){
    for(int i=0;i<n;i++){
        a[i]=cap(a[i],b[i]);
        if(!a[i].ok())return false;
    }
    return true;
}
void sample(int w,int n,int flat){
    A g[5];
    int p[4];
    int z=0;
    for(int i=0;i<n;i++){
        if(i==flat)continue;
        g[z]=sector(chars[w][i]);p[z]=i;
        if((i+1)%n==flat){
            A a=g[z],b=sector(chars[w][flat]);
            g[z]=A(a.c*b.c-a.s*b.s,a.s*b.c+a.c*b.s);
            if(g[z].s.l<=0)return;
        }
        z++;
    }
    // Implications for strict signs of cosine differences.
    int signs[5][2][5] = {};
    for(int r=0;r<(1<<n);r++){
        if(flat>=0 && (r>>flat&1))continue;
        int turns=0;
        for(int i=0;i<n;i++)turns+=((r>>i)^(r>>((i+1)%n)))&1;
        if(turns<4)continue;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            signs[i][(r>>i)&1][j]|=1<<((r>>j)&1);
    }
    for(int k=-N+1;k<N;k++){
        A ref[5];
        const A& a=g[3];const A& b=g[0];const A& c=g[1];const A& e=g[2];
        auto &r=ref[p[0]], &s=ref[p[1]], &t=ref[p[2]], &u=ref[p[3]];
        r=from(I(k*Q,k*Q));
        I D=diagonal(a,b,r);
        if(D.u>=S||D.l<=-S)continue;
        auto y=c.c*e.c-D,bot=c.s*e.s;
        if(y.u>=bot.l||y.l<=-bot.l)continue;
        t=from(div1(y,bot));
        I q=div1(a.c-b.c*D,b.s), q1=div1(e.c-c.c*D,c.s);
        I q2=div1(b.c-a.c*D,a.s), q3=div1(c.c-e.c*D,e.s);
        if((q+q1).l<=0||(q2+q3).l<=0)continue;
        s=endangle(q,a.s*r.s,c,e,t,D);
        u=endangle(q2,b.s*r.s,e,c,t,D);
        if(!t.tighten()||!s.tighten()||!u.tighten())continue;
        for(int i=0;i<n;i++)if(i!=flat){
           // A comparison at one ray of exact strict sign excludes
           // identical links. A zero at a second ray may be given
           // either sign without decreasing the number of changes.
           int low=(ref[i].c.u+S)/Q+1;
           int high=(ref[i].c.l+S-1)/Q;
           for(int dir=0;dir<2;dir++){
             if(dir? low>2*N:ref[i].c.l<=-S)continue;
             auto &bnd=(dir?inc[w][i*(2*N+1)+low]:dec[w][i*(2*N+1)+high]);
             for(int j=0;j<n;j++)if(j!=flat&&j!=i){
               if(signs[i][dir][j]==1)bnd[j].u=min(bnd[j].u,ref[j].c.u);
               if(signs[i][dir][j]==2)bnd[j].l=max(bnd[j].l,ref[j].c.l);
             }
           }
        }
    }
}
void build(int w,int n){
    inc[w].assign(n*(2*N+1),none);
    dec[w].assign(n*(2*N+1),none);
    if(n==4)sample(w,n,-1);
    else for(int i=0;i<n;i++)sample(w,n,i);
    for(int i=0;i<n;i++)for(int k=0;k<2*N;k++){
        int j=i*(2*N+1);
        apply(inc[w][j+k+1],inc[w][j+k],n);
        apply(dec[w][j+2*N-k-1],dec[w][j+2*N-k],n);
    }
}
bool bound(int w,int n,A* side){
    if(n==3)return true;
    if(inc[w].empty())build(w,n);
    Bound r=none;
    for(int i=0;i<n;i++){
        int L=(side[i].c.l+S)/Q, U=(side[i].c.u+S+Q-1)/Q;
        if(!apply(r,inc[w][i*(2*N+1)+L],n))return false;
        if(!apply(r,dec[w][i*(2*N+1)+U],n))return false;
    }
    for(int i=0;i<n;i++)if(!side[i].meet(A(r[i])))return false;
    return true;
}
}
