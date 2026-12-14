// Project the one-rectangle table onto the rows needed in contacts.tex.
// Sector codes and interval operations are those of the original belt proof.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main belt_test_main
#include "../../contraction/rectangles.cpp"
#undef main
#pragma GCC diagnostic pop
#include <set>
using Row=array<int,8>;
int main(){
    Screen scr(256);
    array<int,4> k, id, gap;
    set<Row> kind;
    int tips=0;
    // Read vertices o,e,e',o'.  The ordinary vertices are o,o'.
    // Both e and e' have cost one and lie on a single rectangle.
    for(int a=0; a<6; ++a)for(int b=0;b<6;++b)
    for(int c=0; c<6; ++c)for(int d=0;d<6;++d)
    for(int i=5;i<=10;++i)for(int j=5;j<=10;++j) {
        id={0,i,j,0};
        k={a,b,c,d};
        array<const Mat*,4> M{};
        for(int m=0;m<4;++m){
            const int l=profile[k[(m+3)%4]].second, r=profile[k[m]].first;
            auto v=corners[id[m]].second;
            auto left=find(v.begin(),v.end(),l);
            if(left==v.end())break;
            v.erase(left);
            auto right=find(v.begin(),v.end(),r);
            if(right==v.end())break;
            v.erase(right);
            if (v.size()>1 && v!=vector<int>{60,60})
                throw logic_error("two untested sectors");
            gap[m]=v.empty()?0:v.size()==2?-120:v[0];
            M[m]=&scr.matrix(l,r,gap[m]);
        }
        if(!M[3] || !scr.cycle(M)) continue;
        ++tips;
        if(d==4)continue; // the ordinary vertices share a rectangle side
        if((d!=5 || (a!=0 && !(a==1 && i==7))
                 || (c!=0 && !(c==2 && j==7))) &&
           !(d==0 && a==5 && c==5 && i==8 && j==8))
            throw logic_error("unaccounted cost 1,1 pair");
        kind.insert({0,a,i,b,j,c,0,d});
    }
    printf("Oriented rows after the interval test, o,e,e',o' fixed\n");
    printf("surviving: %d, with point contacts: %zu\n",tips,kind.size());
    for(auto row:kind){
        for(int q:row)printf(" %d",q);
        printf("\n");
    }
}
