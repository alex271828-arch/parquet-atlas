// Compute whether each proposed face-neighbor occurs in a whole closed collar.
// The rows of a Boolean matrix are sets. A facet is a cycle constraint whose
// first neighbor is remembered through a forward pass and a backward pass.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
using std::vector;
struct Bits {
    int blocks;
    vector<uint64_t> data;
    Bits(int rows, int columns):blocks((columns+63)/64),data(size_t(rows)*blocks) {}
    uint64_t* row(int i) {return data.data()+size_t(i)*blocks;}
    const uint64_t* row(int i) const {return data.data()+size_t(i)*blocks;}
    bool has(int i,int j) const{return (row(i)[j/64]>>(j%64))&1;}
    void set(int i,int j){row(i)[j/64]|=uint64_t(1)<<(j%64);}
    void add(int i,const Bits& src,int j){
        auto a=row(i); auto b=src.row(j);
        for(int k=0;k<blocks;k++)a[k]|=b[k];
    }
    bool overlap(int i,const Bits& src,int j) const{
        auto a=row(i),b=src.row(j);
        for(int k=0;k<blocks;k++)if(a[k]&b[k])return true;
        return false;
    }
};
int main() {
    std::ios::sync_with_stdio(false);
    int n,m;if(!(std::cin>>n>>m))return 1;
    vector<int> back(n),forth(n),mirror(n),steps(n);
    vector<vector<int>> candidates(n),faces(m);
    for(int i=0;i<n;i++){
        int d;std::cin>>back[i]>>forth[i]>>mirror[i]>>steps[i]>>d;
        candidates[i].resize(d);
        for(int& v:candidates[i])std::cin>>v;
    }
    for(auto& face:faces){int k;std::cin>>k;face.resize(k);for(int& v:face)std::cin>>v;}
    for(;;){
        vector<Bits> reach; for(int k=0;k<3;k++)reach.emplace_back(n,n);
        for(int i=0;i<n;i++)for(int j:candidates[i])reach[0].set(i,j);
        for(int k=1;k<3;k++)
            for(int i=0;i<n;i++)for(int j:candidates[i])reach[k].add(i,reach[k-1],j);
        Bits kept(n,n);
        for(auto face:faces){
            auto shortest=std::min_element(face.begin(),face.end(),[&](int a,int b){
                return candidates[a].size()<candidates[b].size();});
            std::rotate(face.begin(),shortest,face.end());
            int k=face.size(), first=candidates[face[0]].size();
            if(!first)continue;
            // x[i] is the neighbor of oriented edge i. transitions into x[i]
            // need k_v-2 remaining steps around the actual intervening vertex.
            vector<vector<vector<int>>> prev(k);
            vector<Bits> from,to;
            for(int i=0;i<k;i++){
                const auto& ys=candidates[face[i]];
                const auto& xs=candidates[face[(i+k-1)%k]];
                prev[i].resize(ys.size());
                auto& links=reach[steps[face[i]]-1];
                for(int y=0;y<(int)ys.size();y++)for(int x=0;x<(int)xs.size();x++)
                    if(links.has(ys[y],back[xs[x]]))prev[i][y].push_back(x);
                from.emplace_back(ys.size(),first);to.emplace_back(ys.size(),first);
            }
            for(int x=0;x<first;x++){
                from[0].set(x,x);
                for(int y:prev[0][x])to[k-1].set(y,x);
            }
            for(int i=1;i<k;i++)for(int y=0;y<(int)prev[i].size();y++)
                for(int x:prev[i][y])from[i].add(y,from[i-1],x);
            for(int i=k-1;i>0;i--)for(int y=0;y<(int)prev[i].size();y++)
                for(int x:prev[i][y])to[i-1].add(x,to[i],y);
            for(int i=0;i<k;i++){
                int e=face[i];
                for(int j=0;j<(int)candidates[e].size();j++)if(from[i].overlap(j,to[i],j)){
                    int y=candidates[e][j];
                    kept.set(e,y);kept.set(mirror[forth[e]],mirror[back[y]]);
                }
            }
        }
        bool changed=false;
        for(int i=0;i<n;i++){
            auto& a=candidates[i];size_t original=a.size();
            a.erase(std::remove_if(a.begin(),a.end(),[&](int j){
                return !kept.has(i,j)||!kept.has(back[j],forth[i]);}),a.end());
            changed|=a.size()!=original;
        }
        if(!changed)break;
    }
    for(auto& a:candidates){for(int j:a)std::cout<<j<<' ';std::cout<<'\n';}
}
