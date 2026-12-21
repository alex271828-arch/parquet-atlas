// Propose a certificate to the independent Python checker.
#include <iostream>
#include "rank5.hpp"
int main(){
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    int m;
    while(std::cin>>m){
        if (m<1 || m>2000) return 2;
        std::vector<int> k(m),n(m),o(m);
        for(int i=0;i<m;i++)if(!(std::cin>>k[i]>>n[i]>>o[i]))return 2;
        try{
            rank5::Matrix a(true);
            a.build(m,k.data(),[&](int j){return n[j];},o.data());
            std::vector<rank5::Q> proof;
            bool ok=a.solve(proof);
            std::cout<<int(ok);
            for(auto& v:proof) std::cout<<' '<<v.a<<' '<<v.b<<' '<<v.d;
            std::cout<<'\n';
        }catch(const rank5::Indeterminate&){
            std::cout<<"?\n";
        }
    }
    return std::cin.eof()?0:1;
}
