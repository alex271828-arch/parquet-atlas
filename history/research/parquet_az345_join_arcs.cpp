// Count unordered joins along proper boundary arcs. Source disks are already
// canonical. Count partner signatures, including their automorphisms, before
// materializing any candidate parent. Also count actual cuts of accepted disks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Path = std::vector<int>;
using Count = std::uint64_t;
struct Sector {
    int degree=0, sum=0, largest=0;
    int key() const { return (degree*361+sum)*121+largest; }
    static Sector unpack(int k) {return {k/121/361,(k/121)%361,k%121};}
};
constexpr int angle[]{0,0,0,60,90,108,120};
struct Disk {
    int n=0, w=0;
    std::vector<Path> faces, words;
    std::array<std::array<int,11>,11> dart{};
    std::array<Sector,11> fan{};
    Path rim;
    std::array<int,11> index{};
    std::vector<Path> automorphisms;
    explicit Disk(const std::string& line){
        std::istringstream in(line);std::string face;
        while(in>>face) {
            Path v,a;
            std::istringstream fs(face);std::string corner;
            while(std::getline(fs,corner,',')){
                auto slash=corner.find('/');int x=std::stoi(corner.substr(0,slash)),label=std::stoi(corner.substr(slash+1));
                if(x<0||x>=11||label<3||label>6)throw std::runtime_error("invalid disk");
                n=std::max(n,x+1);v.push_back(x);a.push_back(label);
                ++fan[x].degree;fan[x].sum+=angle[label];fan[x].largest=std::max(fan[x].largest,angle[label]);
            }
            int m=v.size();w+=m-2;
            for(int j=0;j<m;++j)dart[v[j]][v[(j+1)%m]]=8*faces.size()+j+1;
            faces.push_back(v);words.push_back(a);
        }
        std::array<int,11> next;next.fill(-1);int x=-1;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(dart[i][j]&&!dart[j][i]){x=i;next[i]=j;}
        if(x<0)throw std::runtime_error("missing rim");
        index.fill(-1);int start=x;
        do{if(x<0||index[x]>=0)throw std::runtime_error("bad rim");
           index[x]=rim.size();rim.push_back(x);x=next[x];}while(x!=start);
        int r=rim.size();
        if(2*n-r-2!=w)throw std::runtime_error("bad disk Euler count");
        auto root=walk(0,1);
        for(int j=0;j<r;++j)for(int sign:{1,-1}){
            bool fits=true;
            for(int t=0;t<r;++t)if(fan[rim[t]].key()!=fan[rim[(j+sign*t+r)%r]].key()){fits=false;break;}
            if(!fits)continue;
            auto image=walk(j,sign);
            if(root.first!=image.first)continue;
            Path perm(n);
            for(int t=0;t<n;++t)perm[root.second[t]]=image.second[t];
            automorphisms.push_back(perm);
        }
    }
    std::pair<std::string,Path> walk(int start,int sign) const {
        int r=rim.size(),x=rim[start],y=rim[(start+sign+r)%r];
        int d=(sign>0?dart[x][y]:dart[y][x])-1;
        std::vector<std::pair<int,int>> q{{d/8,int((d%8+(sign<0))%faces[d/8].size())}};
        unsigned seen=1u<<(d/8);
        std::array<int,11> label;label.fill(-1);Path order;std::string code;
        for(size_t z=0;z<q.size();++z){
            auto [f,at]=q[z];const auto &v=faces[f];int m=v.size();code.push_back(m);
            for(int j=0;j<m;++j){
                int k=(at+sign*j+m)%m,a=v[k],b=v[(k+sign+m)%m];
                if(label[a]<0){label[a]=order.size();order.push_back(a);}
                code.push_back(8*label[a]+words[f][k]);
                int e=(sign>0?dart[b][a]:dart[a][b])-1;
                if(e<0 || (seen & (1u<<(e/8))))continue;
                seen|=1u<<(e/8);q.emplace_back(e/8,(e%8+(sign<0))%faces[e/8].size());
            }
        }
        if(int(order.size())!=n)throw std::runtime_error("disconnected");
        return {code,order};
    }
    int flag(int start,int sign) const {
        int r=rim.size(),id=2*r;
        for(const auto &perm:automorphisms){
            int x=index[perm[rim[start]]],y=index[perm[rim[(start+sign+r)%r]]];
            id=std::min(id,2*x+int(y!=(x+1)%r));
        }
        return id;
    }
    // Both ends are on the rim; all other vertices must be internal.
    // Orbits of these paths are the possible separating seams of this disk.
    Count cuts() const {
        std::set<Path> codes;
        auto grow=[&](auto&& self,Path &p,unsigned used)->void{
            int a=p.back();
            for(int b=0;b<n;++b){
                if((used&(1u<<b))||!dart[a][b]||!dart[b][a])continue;
                p.push_back(b);
                if(index[b]<0)self(self,p,used|(1u<<b));
                else if(b>p.front()){
                    Path best;
                    for(const auto &perm:automorphisms){
                        Path t;for(int v:p)t.push_back(perm[v]);
                        if(t.front()>t.back())std::reverse(t.begin(),t.end());
                        if(best.empty()||t<best)best=std::move(t);
                    }
                    codes.insert(best);
                }
                p.pop_back();
            }
        };
        for(int v:rim){Path p{v};grow(grow,p,1u<<v);}
        return codes.size();
    }
};
struct Key {
    int w,n,r;
    Path word;
    bool operator<(const Key &other)const{return std::tie(w,n,r,word)<std::tie(other.w,other.n,other.r,other.word);}
};
struct Multiplicity {Count all=0,fixed=0;};
struct Burnside {
    Count pairs=0,fixed=0,self=0,swapped=0;
    Count orbits()const{
        Count sum=pairs+fixed+self+swapped;
        if(sum%4)throw std::runtime_error("nonintegral orbit count");
        return sum/4;
    }
};
struct Row {Count disks=0,nontrivial=0,seams=0;Burnside raw,compatible;};
bool local_fits(const Path &a,const Path &b,bool reverse=false){
    for(size_t i=0;i<a.size();++i){
        Sector x=Sector::unpack(a[i]),y=Sector::unpack(b[reverse?b.size()-1-i:i]);
        int d=x.degree+y.degree,s=x.sum+y.sum,max=std::max(x.largest,y.largest);
        if(i==0 || i+1==a.size()){
            if(d+1>5 || s+60>=360)return false;
        }else if(d<3 || d>5 || s>=360 || 2*max>=s)return false;
    }
    return true;
}
}
int main(int argc,char **argv){
    if(argc!=3){std::cerr<<"join-arcs max_weight max_vertices < disk-files\n";return 2;}
    int mw=std::stoi(argv[1]),nv=std::stoi(argv[2]);
    if(nv>11 || mw>12)throw std::runtime_error("small pilot only");
    std::vector<Row> stat(mw+1);
    std::vector<std::map<Key,Multiplicity>> signatures(nv);
    std::string line;
    while(std::getline(std::cin,line)){
        Disk d(line);if(d.w>mw||d.n>nv)continue;
        Row &row=stat[d.w];++row.disks;
        if(d.faces.size()>1){++row.nontrivial;auto c=d.cuts();if(!c)throw std::runtime_error("no admissible cut");row.seams+=c;}
        if(d.w==mw)continue;
        int r=d.rim.size();
        for(int j=0;j<r;++j)for(int s:{1,-1}){
            int id=d.flag(j,s);if(id!=2*j+int(s<0))continue;
            Path signature{d.fan[d.rim[j]].key()};
            for(int k=1;k<r;++k){
                int end=(j+k*s+r)%r;signature.push_back(d.fan[d.rim[end]].key());
                auto &z=signatures[k][{d.w,d.n,r,signature}];
                ++z.all;z.fixed+=(d.flag(end,-s)==id);
            }
        }
    }
    for(size_t k=1;k<signatures.size();++k){
        auto &types=signatures[k];
        for(const auto &[a,x]:types){
            for(const auto &[b,y]:types){
                if(a.w+b.w>mw)break;
                if(a.n+b.n-int(k)-1>nv || a.r+b.r-2*int(k)<3)continue;
                Row& z=stat[a.w+b.w];z.raw.pairs+=x.all*y.all;z.raw.fixed+=x.fixed*y.fixed;
                if(local_fits(a.word,b.word)){
                    z.compatible.pairs+=x.all*y.all;z.compatible.fixed+=x.fixed*y.fixed;
                }
            }
            if(2*a.w>mw || 2*a.n-int(k)-1>nv || 2*a.r-2*int(k)<3)continue;
            Row&z=stat[2*a.w];z.raw.self+=x.all;z.raw.swapped+=x.all;
            if(local_fits(a.word,a.word))z.compatible.self+=x.all;
            if(local_fits(a.word,a.word,true))z.compatible.swapped+=x.all;
        }
    }
    std::cout<<"weight disks composite_disks size_eligible_arc_alignments local_compatible seams_in_retained_disks\n";
    for(int w=1;w<=mw;++w){const auto&z=stat[w];std::cout<<w<<' '<<z.disks<<' '<<z.nontrivial<<' '<<z.raw.orbits()<<' '<<z.compatible.orbits()<<' '<<z.seams<<'\n';}
}
