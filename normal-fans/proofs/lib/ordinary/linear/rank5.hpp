// Tangent balance over Q(t), t = 2 cos(2 pi/5), t^2=1-t.
// A failure of bounded arithmetic is inconclusive. Final certificates can
// be checked by the arbitrary-precision Python reader without this header.
#pragma once
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>

namespace rank5 {
struct Indeterminate {};
using Z=std::int64_t;
struct Q {
    // Store (a+b*t)/d in reduced form, 0<d. Bound normalize inputs with
    // at most three products of 28-bit integers before signed summation.
    static constexpr Z M = Z(1)<<28;
    Z a,b,d;
    Q(Z x=0) : a(x), b(0), d(1) {}
    Q(Z x,Z y,Z h) {
        if(!h)throw Indeterminate{};
        if(x==0 && y==0) {a=b=0; d=1;return;}
        if(h!=1){
            Z g=std::gcd(std::gcd(x,y),h);
            if(h<0)g=-g;
            if(g!=1){x/=g; y/=g; h/=g;}
        }
        if(x<=-M||x>=M||y<=-M||y>=M||h>=M)throw Indeterminate{};
        a=x;b=y;d=h;
    }
    explicit operator bool() const {return a||b;}
    int sign() const{
        // 2 d q = (2a-b) + b sqrt(5).
        Z p=2*a-b;
        if(p>=0 && b>=0)return (p||b);
        if(p<=0 && b<=0)return -1;
        return ((p*p>5*b*b)==(p>0))?1:-1;
    }
    Q operator-() const { return {-a,-b,d}; }
    Q operator+(const Q& y) const {
        if(!y)return *this;
        if(!*this)return y;
        if(d==y.d)return {a+y.a,b+y.b,d};
        return {a*y.d+d*y.a,b*y.d+d*y.b,d*y.d};
    }
    Q operator*(const Q& y) const {
        if(!*this||!y)return Q();
        if(!b&&a==d)return y;
        if(!y.b&&y.a==y.d)return *this;
        Z t=b*y.b;
        return {a*y.a+t,a*y.b+b*y.a-t,d*y.d};
    }
    Q inv() const {return {(a-b)*d,-b*d,a*a-a*b-b*b};}
};

struct Step {int i,j; Q x;};
struct Node {
    int start=0,count=0, compass=0;
};
struct Matrix {
    int columns=0;
    std::vector<std::vector<Q>> r;
    std::vector<int> base;  // row for each basic column, or -1
    std::vector<Step> log;
    bool proof;
    explicit Matrix(bool p):proof(p){}
    template<class Next>
    void build(int nd,const int* k,Next next,const int* o) {
        // An equation is used only when a node ring is closed. Columns
        // are paired walls, ordered by their lesser dart.
        std::vector<int> col(nd,-1);
        for(int i=0;i<nd;i++)if(o[i]>=0){
            if(o[i]>=nd||o[o[i]]!=i||o[i]==i)throw Indeterminate{};
            if(i<o[i])col[i]=col[o[i]]=columns++;
        }
        base.assign(columns,-1);
        std::vector<bool> seen(nd);
        std::vector<int> touched(columns,-1);
        for(int i=0;i<nd;i++)if(!seen[i]){
            int j=i, h=1;
            while(j>=0 && j<nd && !seen[j]){
                seen[j]=true;
                if(k[j]<3||k[j]>6)throw Indeterminate{};
                h=std::lcm(h,k[j]);
                j=next(j);
            }
            if(j!=i)continue;
            if(h!=3 && h!=4 && h!=5 && h!=6)throw Indeterminate{};
            int z=(int)r.size();
            r.emplace_back(columns);
            r.emplace_back(columns);
            Q x=1,y=0,t = h==5?Q(0,1,1):Q(h==3?-1:h==4?0:1);
            int total=0;
            do{
                int e=col[j];
                if(e<0||touched[e]==i)throw Indeterminate{};
                touched[e]=i;
                int delta=h/k[j]; total+=delta;
                for(int b=0;b<delta;b++){
                    Q c=x+t*y;
                    x=-y; y=c;
                }
                r[z][e]=x;
                r[z+1][e]=y;
                j=next(j);
            }while(j!=i);
            if(total!=h)throw Indeterminate{};
        }
    }
    // Complete Gauss-Jordan rows only against the chosen basis. A
    // nonnegative nonzero equation is itself a separating functional.
    void subtract(int i,int j,int p) {
        if(!r[i][p])return;
        auto a=-r[i][p];
        if(proof)log.push_back({i,j,a});
        for(int e=0;e<columns;e++)if(r[j][e])
            r[i][e]=r[i][e]+a*r[j][e];
    }
    void pivot(int i,int p){
        if(r[i][p].a!=1 || r[i][p].d!=1 || r[i][p].b){
            auto q=r[i][p].inv();
            if(proof)log.push_back({i,-1,q});
            for(auto& x:r[i])if(x)x=x*q;
        }
        for(int j:base)if(j>=0)subtract(j,i,p);
        base[p]=i;
    }
    bool fail(int i,std::vector<Q>& out) const {
        if(proof){
            out.assign(r.size(),Q());
            out[i]=1;
            for(int h=(int)log.size()-1;h>=0;--h){
                const auto &s=log[h];
                if(!out[s.i])continue;
                Q t=out[s.i]*s.x;
                if(s.j<0)out[s.i]=t;
                else out[s.j]=out[s.j]+t;
            }
        }
        return false;
    }
    bool solve(std::vector<Q>& out){
        std::vector<int> order,counts;
        for(int i=0;i<(int)r.size();i++){
            int nz=0;
            for(auto& x:r[i])if(x)nz++;
            order.push_back(i); counts.push_back(nz);
        }
        std::stable_sort(order.begin(),order.end(),[&](int i,int j){return counts[i]<counts[j];});
        for(int i:order){
            for(int p=0;p<columns;p++)if(base[p]>=0)subtract(i,base[p],p);
            int p=0;
            while(p<columns&&!r[i][p])++p;
            if(p==columns)continue;
            pivot(i,p);
            bool both=false;
            for(auto& x:r[i])if(x.sign()<0){both=true;break;}
            if(!both)return fail(i,out);
        }
        // Dual simplex with zero objective for A(1+z)=0 and z>=0.
        // Least indexed infeasible basic variable, then least entering.
        for(int round=0;round<5000;round++){
            if(proof)out.assign(columns,Q(1));
            int p=0;
            for(;p<columns;p++)if(base[p]>=0){
                Q s;
                for(auto& x:r[base[p]])s=s+x;
                if(s.sign()>0)break;
                if(proof)out[p]=Q(1)+(-s);
            }
            if(p==columns)return true;
            int i=base[p],q=0;
            while(q<columns&&r[i][q].sign()>=0)++q;
            if(q==columns)return fail(i,out);
            base[p]=-1;
            pivot(i,q);
        }
        throw Indeterminate{};
    }
};
template<class Next>
inline bool test(int nd,const int*k,Next n,const int*o){
    try {
        Matrix mat(false);
        mat.build(nd,k,n,o);
        std::vector<Q> ignored;
        return mat.solve(ignored);
    }catch(const Indeterminate&){return true;}
}
inline bool possible(int nd,const int*k,const int*n,const int*o){
    return test(nd,k,[n](int d){return n[d];},o);
}
inline bool partial(int nd,const int*k,const int*s,const int*o){
    return test(nd,k,[s,o](int d){return o[d]<0?-1:s[o[d]];},o);
}
} // namespace rank5
