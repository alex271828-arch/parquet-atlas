#pragma once
#include <array>
#include <cstdint>
#include <stdexcept>
namespace az345_outer_shortcut {
inline int shortest(int n,int nf,const unsigned char*sizes,const unsigned char*cycles,
                    unsigned *inside=nullptr, uint64_t *cut=nullptr) {
    if(n>13||nf>=32)throw std::invalid_argument("benchmark supports up to 13 vertices");
    std::array<std::array<uint64_t,13>,13> edge{};
    std::array<unsigned,13> adj{};
    std::array<unsigned,64> incident{};
    std::array<int,32> weights{};
    std::array<std::array<uint64_t,32>,32> dual{};
    std::array<unsigned,32> dualadj{};
    const unsigned char *p=cycles;int ne=0;
    for(int f=0;f<nf;++f) {
        weights[f]=sizes[f]-2;
        for(int i=0;i<sizes[f];++i){
            int a=p[i],b=p[(i+1)%sizes[f]];adj[a]|=1u<<b;
            if(!edge[a][b])edge[a][b]=edge[b][a]=uint64_t(1)<<ne++;
            incident[__builtin_ctzll(edge[a][b])]|=1u<<f;
        }
        p+=sizes[f];
    }
    for(int e=0;e<ne;++e){
        if(__builtin_popcount(incident[e])!=2)throw std::logic_error("open map");
        int a=__builtin_ctz(incident[e]),b=__builtin_ctz(incident[e]&(incident[e]-1));
        dual[a][b]=dual[b][a]=uint64_t(1)<<e;dualadj[a]|=1u<<b;dualadj[b]|=1u<<a;
    }
    auto balanced=[&](uint64_t seam){
        unsigned seen=1,todo=1;int w=0;
        while(todo){
            int a=__builtin_ctz(todo);todo&=todo-1;w+=weights[a];
            if(w>n-1)return false;
            for(unsigned opts=dualadj[a]&~seen;opts;opts&=opts-1){
                int b=__builtin_ctz(opts);if(dual[a][b]&seam)continue;
                seen|=1u<<b;todo|=1u<<b;
            }
        }
        if(w<n-3)return false;
        if(inside)*inside=seen;
        if(cut)*cut=seam;
        return true;
    };
    for(int r=3;r<=n;++r){
        for(int start=0;start<n-r+1;++start) {
            unsigned possible=((1u<<n)-1)&~((2u<<start)-1);
            for(unsigned initial=adj[start]&possible;initial;initial&=initial-1) {
                int second=__builtin_ctz(initial);
                auto dfs=[&](auto &&visit,int pos,int remaining,unsigned free,uint64_t edges)->bool{
                    if(!remaining)return pos>second&&edge[pos][start]&&balanced(edges|edge[pos][start]);
                    unsigned opts=adj[pos]&free;
                    if(remaining==1)opts&=adj[start];
                    while(opts){
                        int v=__builtin_ctz(opts);opts&=opts-1;
                        if(visit(visit,v,remaining-1,free^(1u<<v),edges|edge[pos][v]))return true;
                    }
                    return false;
                };
                if(dfs(dfs,second,r-2,possible^(1u<<second),edge[start][second]))return r;
            }
        }
    }
    throw std::logic_error("no balanced rim on polyhedral host");
}
}
