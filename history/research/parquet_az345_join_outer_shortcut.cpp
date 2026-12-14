// Determine the shortest near-vertex-balanced separating rim on each eligible
// polyhedral host. This depends only on topology and can precede face marking.
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
namespace {
std::map<int,uint64_t> histogram;

}
#include "parquet_az345_join_outer_shortcut.hpp"
extern "C" void az345_host(int n,int nf,const unsigned char*sizes,const unsigned char*cycles,
                           int,const unsigned char*,int) {++histogram[az345_outer_shortcut::shortest(n,nf,sizes,cycles)];}
extern "C" void az345_summary(int n,int r,int m) {
    std::cout<<"V="<<n<<" shard="<<r<<"/"<<m;
    for(auto [k,count]:histogram)std::cout<<" rim"<<k<<"="<<count;
    std::cout<<"\n";
}
