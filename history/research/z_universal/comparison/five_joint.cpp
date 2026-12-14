// Standalone measurements on queue fragments and independent positive controls.
#include "five_joint.hpp"
#include <iostream>
#include <ctime>
using namespace std;
struct Patch {
    int nf,nd,dface[300],vcl[300],twin[300],dprev[300];
    char ft[92];
    uint8_t domains[92];
};
int main(int argc,char **argv) {
    if(argc!=2) throw runtime_error("missing link table");
    joint_links::Tables tab(argv[1]);
    string id;
    while(cin>>id) {
        Patch p{};
        cin>>p.nf;
        if (p.nf<1 || p.nf>92) throw runtime_error("invalid faces");
        for(int f=0;f<p.nf;++f) {
            int mask;
            cin>>p.ft[f]>>mask;
            p.domains[f]=mask;
            int n=p.ft[f]=='T'?3:p.ft[f]=='P'?5:4;
            if (p.nd+n>300) throw runtime_error("dart overflow");
            for(int i=0;i<n;++i) {
                int d=p.nd+i;
                p.dface[d]=f; p.dprev[d]=p.nd+(i+n-1)%n;
                cin>>p.twin[d]>>p.vcl[d];
            }
            p.nd+=n;
        }
        if(!cin) throw runtime_error("bad dart data");
        uint8_t dom[92];
        copy_n(p.domains,p.nf,dom);
        auto start=clock();
        bool possible=joint_links::feasible(p,tab,dom);
        int removed=0;
        if (possible) for (int i=0;i<p.nf;++i)
            removed+=__builtin_popcount(p.domains[i]^dom[i]);
        cout<<id<<" "<<possible<<" "<<removed<<" "<<double(clock()-start)/CLOCKS_PER_SEC<<"\n";
    }
}
