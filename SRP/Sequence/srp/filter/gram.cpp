// The interval contractor in local_gram.py, specialized to closed Census
// maps. Each endpoint is a multiple of 2^-52. Products use signed int128.
// Every variable stays in [-1,1]. Each determinant sum has absolute value
// at most 24, so its scaled endpoints fit in int64 even without cancellation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
using I = std::int64_t;
using Wide = __int128;
constexpr I S = I(1) << 52;
struct Box {
    I lo, hi;
};
constexpr Box one{S,S}, full{-S,S};

I floor_scaled(Wide x) { return I(x >= 0 ? x/S : -((-x+S-1)/S)); }
I ceil_scaled(Wide x) { return -floor_scaled(-x); }
Box add(Box a, Box b) { return {a.lo+b.lo,a.hi+b.hi}; }
Box sub(Box a, Box b) { return {a.lo-b.hi,a.hi-b.lo}; }
Box twice(Box a) { return {2*a.lo,2*a.hi}; }
Box mul(Box a, Box b) {
    const Wide p = Wide(a.lo)*b.lo, q = Wide(a.lo)*b.hi;
    const Wide r = Wide(a.hi)*b.lo, s = Wide(a.hi)*b.hi;
    return {floor_scaled(std::min({p,q,r,s})), ceil_scaled(std::max({p,q,r,s}))};
}
Box sq(Box a) {
    const Wide p = Wide(a.lo)*a.lo, q = Wide(a.hi)*a.hi;
    return {a.lo<=0 && a.hi>=0 ? 0 : floor_scaled(std::min(p,q)), ceil_scaled(std::max(p,q))};
}
I ceil_root(I x) {
    const Wide a = Wide(x)*S;
    // Floating point proposes the integer. Exact squares decide the bound.
    I k = I(std::sqrt(double(a)));
    while (Wide(k)*k<a) ++k;
    while (k>0 && Wide(k-1)*(k-1)>=a) --k;
    return k;
}
bool meet(Box &a, Box b) {
    a.lo=std::max(a.lo,b.lo);
    a.hi=std::min(a.hi,b.hi);
    return a.lo<=a.hi;
}
Box triple(Box a, Box b, Box c) { return twice(mul(mul(a,b),c)); }
Box det3(Box a, Box b, Box c) {
    return sub(add(one,triple(a,b,c)),add(add(sq(a),sq(b)),sq(c)));
}
Box det4(Box a, Box b, Box c, Box d, Box e, Box f) {
    Box v=one;
    for (Box x:{a,b,c,d,e,f}) v=sub(v,sq(x));
    for (Box w:{triple(a,b,d),triple(a,c,e),triple(b,c,f),triple(d,e,f)}) v=add(v,w);
    for (Box w:{mul(sq(a),sq(f)),mul(sq(b),sq(e)),mul(sq(c),sq(d))}) v=add(v,w);
    for (Box w:{mul(mul(a,b),mul(e,f)),mul(mul(a,c),mul(d,f)),mul(mul(b,c),mul(d,e))})
        v=sub(v,twice(w));
    return v;
}

struct Star {
    int degree=0;
    int in[5],out[5],size[5],rays[5],opposite[5],key[5][5];
    int index(int u) const {
        for(int i=0; i<degree; ++i) if(rays[i]==u) return i;
        return -1;
    }
};

struct Union {
    std::vector<int> parent;
    int create() {
        int k=int(parent.size());
        parent.push_back(k);
        return k;
    }
    int root(int i) {
        while(parent[i]!=i) {
            parent[i]=parent[parent[i]];
            i=parent[i];
        }
        return i;
    }
    void merge(int i, int j) { parent[root(i)] = root(j); }
};

// Keep the first copy of each ordered tuple, matching the reference pass.
// A chain of tuples sharing their first variable avoids allocating hash nodes.
template<int N> struct Constraints {
    std::vector<std::array<int,N>> rows;
    std::vector<int> head, next;
    explicit Constraints(int n):head(n,-1) { rows.reserve(n); next.reserve(n); }
    void append(std::array<int,N> row) {
        int &h=head[row[0]];
        for(int k=h; k>=0; k=next[k]) if(rows[k]==row) return;
        next.push_back(h);
        h=int(rows.size());
        rows.push_back(row);
    }
};

int check(int nf, const unsigned char *sizes, int nvtx, const unsigned char *vertices,
          const I *cosine, int limit, int &rounds, int &checks) {
    if(nf<1 || nf>512 || nvtx<1 || nvtx>1280 || limit<1 || limit>32) return -1;
    Star stars[256];
    std::vector<int> order;
    int offset=0;
    for(int f=0; f<nf; ++f) {
        int n=sizes[f];
        if(n<3 || n>11 || offset+n>nvtx) return -1;
        auto face=vertices+offset;
        offset+=n;
        for(int i=0; i<n; ++i) {
            int v=face[i];
            Star &st=stars[v];
            if(st.degree==5) return -1;
            if(st.degree==0) order.push_back(v);
            int j=st.degree++;
            st.in[j]=st.rays[j]=face[(i+n-1)%n];
            st.out[j]=face[(i+1)%n];
            st.size[j]=n;
        }
    }
    if(offset!=nvtx) return -1;
    Union sets;
    sets.parent.reserve(10*order.size());
    for(int v:order) {
        Star &s=stars[v];
        int d=s.degree;
        if(d<3) return -1;
        std::sort(s.rays,s.rays+d);
        for(int i=0; i<d; ++i) {
            if(v==s.rays[i] || (i && s.rays[i]==s.rays[i-1])) return -1;
            for(int j=i+1; j<d; ++j)
                s.key[i][j]=s.key[j][i]=sets.create();
        }
        for(int j=0; j<d; ++j) {
            s.in[j]=s.index(s.in[j]);
            s.out[j]=s.index(s.out[j]);
            if(s.in[j]<0 || s.out[j]<0 || s.in[j]==s.out[j]) return -1;
        }
        for(int i=0; i<d; ++i) {
            int x=-1,y=-1;
            for(int j=0; j<d; ++j) {
                if(s.in[j]==i) x=s.out[j];
                if(s.out[j]==i) y=s.in[j];
            }
            if(x<0 || y<0 || x==y) return -1;
            s.opposite[i]=s.key[x][y];
        }
    }
    for(int v:order) {
        Star &s=stars[v];
        for(int i=0; i<s.degree; ++i) {
            int u=s.rays[i];
            int j=stars[u].index(v);
            if(j<0) return -1;
            if(v<u) sets.merge(s.opposite[i],stars[u].opposite[j]);
        }
    }
    int n=int(sets.parent.size());
    std::vector<Box> domains(n,full);
    for(int v:order) {
        Star &s=stars[v];
        for(int i=0; i<s.degree; ++i) {
            int id=sets.root(s.key[s.in[i]][s.out[i]]);
            int k=s.size[i];
            if(!meet(domains[id], {cosine[2*k],cosine[2*k+1]})) return 1;
        }
    }
    Constraints<3> triples(n);
    Constraints<6> quads(n);
    for(int v:order) {
        Star &s=stars[v];
        int d=s.degree;
        auto key=[&](int x,int y) { return sets.root(s.key[x][y]); };
        for(int a=0; a<d; ++a) for(int b=a+1; b<d; ++b) for(int c=b+1; c<d; ++c) {
            triples.append({key(a,b),key(a,c),key(b,c)});
            for(int e=c+1; e<d; ++e)
                quads.append({key(a,b),key(a,c),key(a,e),key(b,c),key(b,e),key(c,e)});
        }
    }
    for(rounds=1; rounds<=limit; ++rounds) {
        bool changed=false;
        for(auto &row:triples.rows) {
            ++checks;
            if(det3(domains[row[0]],domains[row[1]],domains[row[2]]).hi<0) return 2;
            for(int i=0; i<3; ++i) {
                Box &z=domains[row[i]], x=domains[row[(i+1)%3]], y=domains[row[(i+2)%3]];
                Box before=z;
                I radius=ceil_root(mul(sub(one,sq(x)),sub(one,sq(y))).hi);
                Box center=mul(x,y);
                if(!meet(z,{center.lo-radius,center.hi+radius})) return 1;
                changed |= (before.lo!=z.lo || before.hi!=z.hi);
            }
        }
        for(auto &r:quads.rows) {
            ++checks;
            Box det=det4(domains[r[0]],domains[r[1]],domains[r[2]],domains[r[3]],
                         domains[r[4]],domains[r[5]]);
            if(det.lo>0 || det.hi<0) return 3;
        }
        if(!changed) return 0;
    }
    rounds=limit;
    return 4;
}
} // namespace

extern "C" int srp_local_gram(int nf, const unsigned char *sizes, int nvtx,
      const unsigned char *vertices, const I *cosine, int limit,
      int *rounds, int *checks) noexcept {
    *rounds=*checks=0;
    try { return check(nf,sizes,nvtx,vertices,cosine,limit,*rounds,*checks); }
    catch (...) { return -1; } // unsupported or unavailable: use Python
}
