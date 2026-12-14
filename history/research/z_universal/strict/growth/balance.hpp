// Necessary conditions for a positive length solution. Rows live in
// Z[t], t = (sqrt(5)-1)/2, t^2 = 1-t. Elimination is fraction-free.
// At the arithmetic cutoff we keep the branch unconditionally.
namespace balance {
struct Scalar {
    int a,b;
    bool nonzero() const { return a || b; }
    int sign() const {
        int64_t u=2LL*a-b, v=b;
        if (u>=0 && v>=0) return (u||v);
        if (u<=0 && v<=0) return -1;
        return (u*u>5*v*v ? u>0 : v>0) ? 1 : -1;
    }
};

constexpr int cap=76, bound=10000000;
struct Equation {
    Scalar c[cap];
    uint64_t bits[2];
    void clear(int n) {
        fill_n(c,n,Scalar{0,0});
        bits[0]=bits[1]=0;
    }
    template<class F> void step(F f) const {
        for(int h=0;h<2;h++)
            for(uint64_t t=bits[h];t;t&=t-1) f(64*h+__builtin_ctzll(t));
    }
    void add(int i,int a,int b=0) {
        c[i].a+=a;c[i].b+=b;
        if (c[i].nonzero()) bits[i>>6]|=uint64_t(1)<<(i&63);
        else bits[i>>6]&=~(uint64_t(1)<<(i&63));
    }
    bool mixed() const {
        if (!(bits[0]|bits[1])) return true;
        int pos=0,neg=0;
        step([&](int i){int z=c[i].sign(); pos|=z>0;neg|=z<0;});
        return pos && neg;
    }
    bool reduce(const Equation &p,int i) {
        Scalar u=p.c[i],v=c[i];
        bits[0]|=p.bits[0]; bits[1]|=p.bits[1];
        bool ok=true;
        step([&](int j){
            Scalar x=c[j],y=p.c[j];
            int64_t a=int64_t(u.a)*x.a+int64_t(u.b)*x.b-int64_t(v.a)*y.a-int64_t(v.b)*y.b;
            int64_t b=int64_t(u.a-u.b)*x.b+int64_t(u.b)*x.a-int64_t(v.a-v.b)*y.b-int64_t(v.b)*y.a;
            if (abs(a)>bound || abs(b)>bound) {ok=false;return;}
            c[j]={int(a),int(b)};
            if (!a && !b) bits[j>>6]&=~(uint64_t(1)<<(j&63));
        });
        return ok;
    }
};
struct Pentagon {int e[5], n;};

template<class Find>
bool possible(int n_darts, Find &find, int strict[][2], int count,
              const Pentagon *ps,int np) {
    int idx[max_darts],n=0;
    if (count+np<2) return true;
    fill_n(idx,n_darts,-1);
    auto id=[&](int x) {
        int &q=idx[find(x)];
        if(q<0)q=n++;
        return q;
    };
    for(int i=0;i<count;i++) {
        id(strict[i][0]);id(strict[i][1]);
    }
    for(int i=0;i<np;i++)
        for(int j=0;j<ps[i].n;j++)id(ps[i].e[j]);
    if(n>cap)return true;
    Equation basis[cap],row;
    bool used[cap]={};
    bool overflow=false;
    auto insert=[&]() {
        if(!row.mixed())return false;
        for(int k=0;k<n;k++) if(row.c[k].nonzero() && used[k]) {
            if(!row.reduce(basis[k],k)) {overflow=true;return true;}
            if(!row.mixed()) return false;
        }
        int p=-1;
        row.step([&](int i){
            if(p<0||(!row.c[i].b && abs(row.c[i].a)==1))p=i;
        });
        if(p<0)return true;
        // Keep all old pivots zero in every other row.
        for(int i=0;i<n;i++) if(used[i] && basis[i].c[p].nonzero()) {
            if(!basis[i].reduce(row,p)) {overflow=true;return true;}
            if(!basis[i].mixed()) return false;
        }
        used[p]=true;
        basis[p].bits[0]=row.bits[0];basis[p].bits[1]=row.bits[1];
        copy_n(row.c,n,basis[p].c);
        return true;
    };
    for(int i=0;i<count;i+=2) {
        row.clear(n);
        row.add(id(strict[i][0]),1);
        row.add(id(strict[i][1]),-1);
        row.add(id(strict[i+1][1]),-1);
        if(!insert())return false;
        if(overflow)return true;
    }
    for(int i=0;i<np;i++) {
        const Pentagon &p=ps[i];
        // Four consecutive known edges give one equation, five give two.
        for(int j=0;j<p.n-3;j++) {
            row.clear(n);
            row.add(id(p.e[3+j]),1);
            row.add(id(p.e[j]),-1);
            row.add(id(p.e[1+j]),0,-1);
            row.add(id(p.e[2+j]),0,1);
            if(!insert())return false;
            if(overflow)return true;
        }
    }
    return true;
}
}

