// Unit-ray Gram relations. Every scalar interval endpoint is an integer in units 2^-52.
// Input cosines are certified enclosures from standard_support.local_gram.
#include <cmath>
#include <stdexcept>
#include <limits>
#include <memory>
#include <map>
#include <sstream>

using Wide = __int128_t;
using Scalar = int64_t;
constexpr Scalar S=Scalar(1)<<52, step=2*S/NBIN;
struct Iv {Scalar lo,hi;};
constexpr Iv one{S,S};
Wide floorq(Wide a,Wide b){return a/b-(a%b<0);}
Wide ceilq(Wide a,Wide b){return a/b+(a%b>0);}
Iv add(Iv a,Iv b){return {a.lo+b.lo,a.hi+b.hi};}
Iv sub(Iv a,Iv b){return {a.lo-b.hi,a.hi-b.lo};}
Iv scale(Iv a,int k){return {a.lo*k,a.hi*k};} // k nonnegative
Iv mul(Iv a,Iv b){
    Wide p[]={Wide(a.lo)*b.lo,Wide(a.lo)*b.hi,Wide(a.hi)*b.lo,Wide(a.hi)*b.hi};
    return {Scalar(floorq(*min_element(p,p+4),S)),Scalar(ceilq(*max_element(p,p+4),S))};
}
Iv sq(Iv a){
    Iv mag{(a.lo<=0&&a.hi>=0)?0:min(abs(a.lo),abs(a.hi)),max(abs(a.lo),abs(a.hi))};
    return mul(mag,mag);
}
Scalar isqrt_fixed(Wide p){
    Scalar a=static_cast<Scalar>(sqrt(static_cast<long double>(p)));
    while(Wide(a)*a>p)--a;
    while(Wide(a+1)*(a+1)<=p)++a;
    return a;
}
Iv root_nonneg(Iv a){
    Wide x=max<Wide>(0,Wide(a.lo)*S), y=Wide(a.hi)*S;
    if(y<0)throw logic_error("empty square-root domain");
    Scalar lo=isqrt_fixed(x),hi=isqrt_fixed(y);
    return {lo,hi+(Wide(hi)*hi<y)};
}
Iv det3(Iv a,Iv b,Iv c){return sub(add(one,scale(mul(mul(a,b),c),2)),add(add(sq(a),sq(b)),sq(c)));}
Iv cell(int i){return {-S+i*step,-S+(i+1)*step};}

struct Range{int lo,hi;};
Range cells_ratio(Iv x,Iv y){
    // Positive y. Restrict directly to [-1,1], avoiding unbounded division near singular bins.
    Wide low=2*Wide(S),high=-2*Wide(S);
    for(Scalar a:{x.lo,x.hi})for(Scalar b:{y.lo,y.hi}){
        if(b<=0)throw logic_error("singular denominator");
        low=min(low,floorq(Wide(a)*S,b));
        high=max(high,ceilq(Wide(a)*S,b));
    }
    if(low>S||high<-S)return {1,0};
    low=max<Wide>(low,-S);high=min<Wide>(high,S);
    return {max(0,int(ceilq(low+S,step))-1),min(NBIN-1,int(floorq(high+S,step)))};
}
bool contains(Range r,int i){return r.lo<=i&&i<=r.hi;}
bool zero(Iv x){return x.lo<=0&&x.hi>=0;}
struct Branches{Range plus,minus;};
Branches branches(Iv middle,Iv rad1,Iv rad2,Iv den){
    if(rad1.hi<0||rad2.hi<0)return {{1,0},{1,0}};
    if(den.lo<=0)return {{0,NBIN-1},{1,0}};
    rad1.lo=max<Scalar>(0,rad1.lo);rad2.lo=max<Scalar>(0,rad2.lo);
    Iv root=root_nonneg(mul(rad1,rad2));
    return {cells_ratio(add(middle,root),den),cells_ratio(sub(middle,root),den)};
}
bool crossed4(Iv a,Iv b,Iv c,Iv d,Iv x,Iv y){
    if(det3(b,c,y).lo<=0)return false;
    Iv m=sub(b,mul(c,y)),n=sub(c,mul(b,y)),p=sub(mul(b,c),y);
    Iv c20=add(sub(mul(a,m),mul(x,sub(one,sq(y)))),mul(d,n));
    if(c20.hi>=0)return false;
    Iv c10=sub(sub(mul(x,m),mul(a,sub(one,sq(c)))),mul(d,p));
    Iv c30=sub(sub(mul(x,n),mul(a,p)),mul(d,sub(one,sq(b))));
    return (c10.lo>0&&c30.hi<0)||(c10.hi<0&&c30.lo>0);
}
bool kite(Iv s,Iv t,Iv x,Iv y,bool same){
    if(same)return zero(sub(mul(add(one,x),add(one,y)),scale(sq(s),4)));
    Iv left=mul(sub(one,sq(x)),add(one,y));
    Iv right=scale(sub(add(sq(s),sq(t)),scale(mul(mul(s,t),x),2)),2);
    return zero(sub(left,right));
}

// Compressed contiguous runs for each row of each cyclic table slice.
struct Slice {
    vector<uint32_t> offsets;
    vector<uint32_t> runs;
    int support(int row,Bits const& allowed, int forced=-1) const {
        for(uint32_t k=offsets[row];k<offsets[row+1];++k){
            int lo=runs[k]>>16,hi=runs[k]&65535;
            if(forced>=0){
                if(forced>=lo&&forced<=hi&&allowed.has(forced))return forced;
            }else{
                int first=lo/64,last=hi/64;
                for(int j=first;j<=last;++j){
                    Limb w=allowed.b[j];
                    if(j==first)w&=(~Limb(0))<<(lo%64);
                    if(j==last)w&=(~Limb(0))>>(63-hi%64);
                    if(w)return 64*j+__builtin_ctzll(w);
                }
            }
        }
        return -1;
    }
    void finish(vector<Bits> const& dense){
        offsets.reserve(dense.size()+1);
        for(auto const& b:dense){
            offsets.push_back(runs.size());int lo=-1;
            for(int w=0;w<Bits::W;++w){
                if(b.b[w]==0&&lo<0)continue;
                if(b.b[w]==~Limb(0)&&lo>=0)continue;
                for(int i=64*w;i<64*w+64;++i){
                    if(b.has(i)&&lo<0)lo=i;
                    if(!b.has(i)&&lo>=0){runs.push_back((lo<<16)|(i-1));lo=-1;}
                }
            }
            if(lo>=0)runs.push_back((lo<<16)|(NBIN-1));
        }
        offsets.push_back(runs.size());
    }
};
struct Table{
    int ar;
    array<Slice,3> slices;
    Table(array<int,4> ns,array<Iv,4> const& c):ar(ns[3]?2:3){
        int rows=(ar==2?NBIN:NBIN*NBIN);
        array<vector<Bits>,3> dense;
        for(int i=0;i<ar;++i)dense[i].resize(rows);
        auto pair=[&](int x,int y){dense[0][x].set(y);dense[1][y].set(x);};
        auto triple=[&](int x,int y,int z){
            dense[0][x*NBIN+y].set(z);dense[1][y*NBIN+z].set(x);dense[2][z*NBIN+x].set(y);
        };
        if(ar==2){
            array<array<Branches,NBIN>,2> by_axis;
            for(int axis=0;axis<2;++axis){
                Iv a=c[axis],b=c[(axis+1)%4],cc=c[(axis+2)%4],d=c[(axis+3)%4];
                Iv p=add(mul(a,d),mul(b,cc)),q=add(mul(a,cc),mul(b,d));
                for(int i=0;i<NBIN;++i){
                    Iv x=cell(i);by_axis[axis][i]=branches(sub(p,mul(x,q)),det3(a,b,x),det3(cc,d,x),sub(one,sq(x)));
                }
            }
            for(int i=0;i<NBIN;++i){
                Iv x=cell(i);
                for(int j=0;j<NBIN;++j){
                    auto left=by_axis[0][i],right=by_axis[1][j];
                    if(!(contains(left.plus,j)||contains(left.minus,j))||!(contains(right.plus,i)||contains(right.minus,i)))continue;
                    Iv y=cell(j);
                    if(crossed4(c[0],c[1],c[2],c[3],x,y))continue;
                    if(ns[0]==ns[3]&&ns[1]==ns[2]&&!kite(c[0],c[1],x,y,ns[0]==ns[1]))continue;
                    if(ns[0]==ns[1]&&ns[2]==ns[3]&&!kite(c[0],c[3],y,x,ns[0]==ns[3]))continue;
                    if(ns[0]==ns[2]&&ns[1]==ns[3]&&2*(ns[0]+ns[1])>ns[0]*ns[1]&&
                       !zero(sub(mul(add(one,x),add(one,y)),sq(add(c[0],c[1])))))continue;
                    pair(i,j);
                }
            }
        }else{
            Iv a=c[0],b=c[1],cc=c[2],ac=mul(a,cc),den=sub(one,sq(b));
            array<Iv,NBIN> left{},right{};
            for(int i=0;i<NBIN;++i){left[i]=det3(a,cell(i),b);right[i]=det3(b,cc,cell(i));}
            for(int i=0;i<NBIN;++i){
                if(left[i].hi<0)continue;
                Iv x=cell(i);
                for(int j=0;j<NBIN;++j){
                    if(right[j].hi<0)continue;
                    Iv y=cell(j),centre=sub(add(mul(a,y),mul(x,cc)),mul(b,add(ac,mul(x,y))));
                    auto r=branches(centre,left[i],right[j],den);
                    for(auto rr:{r.plus,r.minus})for(int k=rr.lo;k<=rr.hi;++k)triple(i,j,k);
                }
            }
        }
        for(int i=0;i<ar;++i){slices[i].finish(dense[i]);vector<Bits>().swap(dense[i]);}
    }
};
