// Enclose every outstanding noncollision cell together in a dyadic ancestor,
// proving a single simple root on its sole possible spatial word.
#define main compiled_square_cover_main
#include "square.cpp"
#undef main
int main(int argc,char**argv){
 if(argc!=3)return 2;
 vector<Box> pending;ifstream f(argv[1]);Box b;
 while(f>>b.level>>b.x>>b.y>>b.masks){
     pending.push_back(b);
 }
 if(!f.eof()||pending.empty())return 3;
 uint32_t words=0;
 for(auto c:pending)words|=c.masks;
 if(__builtin_popcount(words)!=1)return 4;
 phi=(C(1)+rootI(C(5)))/C(2);s60=rootI(C(3))/C(2);c108=(C(1)-phi)/C(2);s108=rootI(C(1)-sq(c108));if(bad)return 5;
 for(int j=0;j<5;++j)for(int m=0;m<2;++m)bits[j][m]=group(j,m);
 certificates.open(string(argv[2])+".roots");if(!certificates)return 6;
 ofstream rec(string(argv[2])+".json");
 override_box=true;
 for(int j=0;j<2;++j){
     direct_box[j]=interval(j?pending[0].y:pending[0].x,pending[0].level);
     for(auto q:pending){
         I z=interval(j?q.y:q.x,q.level);
         direct_box[j]={min(direct_box[j].l,z.l),max(direct_box[j].u,z.u)};
     }
 }
 Box union_box{0,0,0,words};
 uint32_t w=feasible<J>(union_box,words);
 if(!w && cert_count==1){
     rec<<setprecision(17)<<"{\"contained_cells\":"<<pending.size()<<",\"bounds\":[["<<direct_box[0].l<<","<<direct_box[0].u<<"],["<<direct_box[1].l<<","<<direct_box[1].u<<"]],\"word\":"<<__builtin_ctz(words)<<",\"krawczyk_unique\":true}\n";return 0;
 }
 rec<<"{\"contained_cells\":"<<pending.size()<<",\"krawczyk_unique\":false}\n";return 7;
}
