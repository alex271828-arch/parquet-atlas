// Necessary convex hinge compatibility around one rectangle, from angles alone.
// All intervals have dyadic endpoints. Trig constants only use integer roots.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr long long S=1<<20;
struct I{long long a,b;};
I operator+(I x,I y){return {x.a+y.a,x.b+y.b};}
I operator-(I x){return {-x.b,-x.a};}
long long fl(long long x,long long d){return x>=0?x/d:-((-x+d-1)/d);}
I operator*(I x,I y){auto p=minmax({x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b});return {fl(p.first,S),-fl(-p.second,S)};}
long long isqrt(long long x){if(x<0)throw runtime_error("negative square root");long long q=sqrt(double(x));while(q*q>x)--q;while((q+1)*(q+1)<=x)++q;return q;}
I sqrt_i(I x){auto lo=isqrt(max(0LL,x.a)*S),hi=isqrt(max(0LL,x.b)*S);return {lo,hi+(hi*hi<x.b*S)};}
I sin_i(I x){long long a=min(abs(x.a),abs(x.b));if(x.a<=0&&x.b>=0)a=0;long long b=max(abs(x.a),abs(x.b));return sqrt_i({S+fl(-b*b,S), S-fl(a*a,S)});}
using Mat=vector<vector<uint64_t>>;
struct Screen{
    int n,blocks;map<int,I> cs,si;vector<I> xx,yy;map<array<int,3>,Mat> table;
    Screen(int N):n(N),blocks((n+63)/64){
        if(n<8||n>2048||2*S%n)throw runtime_error("bad mesh");
        cs[60]={S/2,S/2};cs[90]={0,0};cs[120]={-S/2,-S/2};
        I r=sqrt_i({5*S,5*S});cs[108]={fl(S-r.b,4),-fl(r.a-S,4)};
        for(auto &[a,c]:cs)si[a]=sin_i(c);
        for(int i=0;i<n;++i){xx.push_back({-S+2*S*i/n,-S+2*S*(i+1)/n});yy.push_back(sin_i(xx.back()));}
    }
    const Mat& matrix(int l,int r,int t){auto key=array<int,3>{l,r,t};if(auto it=table.find(key);it!=table.end())return it->second;
        Mat m(n,vector<uint64_t>(blocks));I A=-(cs[l]*si[r]),B=-(si[l]*cs[r]),C=si[l]*si[r];
        I target=t==-120?I{-S/2,S}:t==0?I{S,S}:cs.at(t);
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            I f=A*xx[j]+B*xx[i]+C*(yy[i]*yy[j]);
            if(f.b<target.a||f.a>target.b)continue;
            if((yy[i]*cs[r]+xx[i]*si[r]*yy[j]).b<0)continue;
            if((cs[l]*yy[j]+si[l]*yy[i]*xx[j]).b<0)continue;
            m[i][j/64]|=uint64_t(1)<<(j%64);
        }
        return table.emplace(key,std::move(m)).first->second;
    }
    bool cycle(const array<const Mat*,4>& M){
        for(int start=0;start<n;++start){vector<uint64_t> active=(*M[0])[start];
            for(int j:{1,2}){vector<uint64_t> next(blocks);
                for(int a=0;a<blocks;++a)for(uint64_t mask=active[a];mask;mask&=mask-1){int t=64*a+__builtin_ctzll(mask);for(int b=0;b<blocks;++b)next[b]|=(*M[j])[t][b];}
                active=std::move(next);
            }
            for(int a=0;a<blocks;++a)for(uint64_t mask=active[a];mask;mask&=mask-1){int t=64*a+__builtin_ctzll(mask);if((*M[3])[t][start/64]>>(start%64)&1)return true;}
        }return false;
    }
};
// A side profile lists the two angles across an edge of the rectangle.
// h is the charge (defect-12j)/30. A row lists all non-root angles
// at a rectangle corner. Permuting these gives every cyclic order.
const vector<pair<int,int>> profile={{60,60},{60,120},{120,60},{120,120},{90,90},{108,108}};
const vector<pair<int,vector<int>>> corners={
    {0,{108,90,60}},
    {2,{108,90}}, {2,{60,60,90}}, {2,{120,90}},
    {1,{90,90,60}}, {1,{60,60,60,60}}, {1,{120,60,60}}, {1,{120,120}},
    {1,{108,120}}, {1,{108,60,60}}, {1,{108,108}}
};

// Given an ordinary end, the appropriate cosine interval contains
// 2/sqrt(5) for R, sqrt(1/(2+2b)) for P, sqrt(2(1-b)/3) for 60,
// where b=(1-sqrt(5))/4. Use integer intervals here too.
I forced(int edge){
    I t=sqrt_i({5*S,5*S});
    if(edge==4)return {fl(2*t.a,5),-fl(-2*t.b,5)};
    // 1/(2+2b)=(5+sqrt5)/10, 2(1-b)/3=(3+sqrt5)/6.
    if(edge==5)return sqrt_i({fl(5*S+t.a,10),-fl(-5*S-t.b,10)});
    return sqrt_i({fl(3*S+t.a,6),-fl(-3*S-t.b,6)});
}

int main(int argc,char**argv){
    Screen scr(argc==2?stoi(argv[1]):256);
    int total=0,regular=0,admissible=0,nontriple=0,locked=0;
    map<array<int,4>,int> forms;
    for(int k0=0;k0<6;k0++)for(int k1=0;k1<6;k1++)
    for(int k2=0;k2<6;k2++)for(int k3=0;k3<6;k3++){
        array<int,4> k{k0,k1,k2,k3},t,id;
        auto evaluate=[&](){
            ++total;
            array<const Mat*,4> M;
            for(int j=0;j<4;++j){
                int prev=k[(j+3)%4];
                M[j]=&scr.matrix(profile[prev].second,profile[k[j]].first,t[j]);
            }
            if(!scr.cycle(M))return;
            ++admissible;
            int i=-1,count=0;
            for(int j=0;j<4;++j)if(id[j]){
                ++count;if(!id[(j+3)%4])i=j;
            }
            if(!count){++regular;return;}
            if(count!=2 || i<0 || id[i]<4 || id[(i+1)%4]<4)
                throw logic_error("possible one-tip or opposite-tip row");
            // Every R through one tip now contains the edge of the two
            // tips. At most two R contain the edge. Both tips have odd
            // R counts, hence both have exactly one R. Row 4 has three.
            if(id[i]==4 || id[(i+1)%4]==4)return;
            ++nontriple;
            array<Mat,4> filtered;
            for(int j=0;j<4;++j){
                int a=(j+3)%4;
                if(a==i)continue;  // shared exceptional edge
                I allowed=forced(k[a]);
                filtered[j]=*M[j];
                for(int b=0;b<scr.n;++b){
                    I x=scr.xx[b];
                    if(x.b<allowed.a || x.a>allowed.b)
                        fill(filtered[j][b].begin(),filtered[j][b].end(),0);
                }
                M[j]=&filtered[j];
            }
            if(!scr.cycle(M))return;
            ++locked;
            // Side 0 joins the tips. Both flanks must have angle 60
            // at each end. Opposite must be R or P.
            array<int,4> faces{k[i],k[(i+1)%4],k[(i+2)%4],k[(i+3)%4]};
            if(faces[1] || faces[3] || faces[2]<4)
                throw logic_error("unexpected residual flank");
            ++forms[faces];
        };
        auto gen=[&](auto &&self,int j,int h)->void{
            if(j==4){evaluate();return;}
            int l=profile[k[(j+3)%4]].second,r=profile[k[j]].first;
            for(int p=0;p<int(corners.size());++p){
                auto [cost,v]=corners[p];
                if(h+cost>2)continue;
                auto i=find(v.begin(),v.end(),l);if(i==v.end())continue;v.erase(i);
                i=find(v.begin(),v.end(),r);if(i==v.end())continue;v.erase(i);
                id[j]=p;
                if(v.size()>1 && (v.size()!=2 || v[0]!=60 || v[1]!=60))
                    throw logic_error("unexpected free sector");
                t[j]=v.empty()?0:v.size()==2?-120:v[0];
                self(self,j+1,h+cost);
            }
        };
        gen(gen,0,0);
    }
    printf("cells %d, rows %d, cycle %d, ordinary %d, exceptional %d, unique R %d, fixed %d\n",
      scr.n,total,admissible,regular,admissible-regular,nontriple,locked);
    for(auto [k,n]:forms)printf("edge profiles %d %d %d %d, rows %d\n",k[0],k[1],k[2],k[3],n);
}
