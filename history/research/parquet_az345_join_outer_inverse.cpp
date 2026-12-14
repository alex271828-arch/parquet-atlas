// Independent count of valid all-rim joins through Hamilton cycles of closed
// plantri hosts. Decorating once per cycle orbit under its stabilizer counts
// decorated spheres up to reflection while retaining their seam.
#define az345_host az345_unmarked_host
#include "parquet_az345_native.cpp"
#undef az345_host
#include <map>
#include <functional>
#include <numeric>

extern "C" void az345_host(int n,int nf,const unsigned char *sizes,const unsigned char *cycles,
                           int group_size,const unsigned char *perms,int stride) {
    if(n>10)throw std::logic_error("this benchmark is limited to V<=10");
    std::array<std::array<uint64_t,10>,10> edge{};
    std::array<unsigned,10> neighbors{};
    const unsigned char *v=cycles;
    int edge_count=0;
    for(int f=0;f<nf;++f){
        for(int i=0;i<sizes[f];++i){
            int a=v[i],b=v[(i+1)%sizes[f]];neighbors[a]|=1u<<b;
            if(!edge[a][b])edge[a][b]=edge[b][a]=uint64_t(1)<<edge_count++;
        }
        v+=sizes[f];
    }
    std::vector<unsigned char> subgroup;
    std::array<int,10> path{};
    std::function<void(int,unsigned,uint64_t)> visit=[&](int k,unsigned free,uint64_t mask) {
        int previous=path[k-1];
        if(free){
            unsigned options=free&neighbors[previous];
            while(options){
                int next=__builtin_ctz(options);options&=options-1;
                path[k]=next;
                visit(k+1,free^(1u<<next),mask|edge[previous][next]);
            }
            return;
        }
        if(path[1]>previous||!edge[previous][0])return;
        mask|=edge[previous][0];
        subgroup.resize(n);std::iota(subgroup.begin(),subgroup.end(),0);
        for(int j=1;j<group_size;++j){
            const auto *p=perms+j*stride;
            uint64_t other=0;
            for(int i=0;i<n;++i)other|=edge[p[path[i]]][p[path[(i+1)%n]]];
            if(other<mask)return;
            if(other==mask)subgroup.insert(subgroup.end(),p,p+n);
        }
        az345_unmarked_host(n,nf,sizes,cycles,subgroup.size()/n,subgroup.data(),n);
    };
    visit(1,(1u<<n)-2,0);
}
