// Count the work of forming all vertex-star profiles on the pass Z alphabet.
// The table is the coefficient array of the product of (1 - monomial)^(-1)
// over the allowed unoriented cyclic vertex stars. Each split into A and Z is
// counted separately at the end, exactly as in a face-inventory sweep.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Count = unsigned __int128;
struct Totals {
    Count profiles = 0, obtuse = 0;
};
struct Star {
    int pent, charge, surplus, right, obtuse;
};
struct Coefficients {
    // A star with j pentagons and charge h contributes between -2(j+h) and
    // 4(j+h) to the number of acute corners minus obtuse corners.
    int lower = 0, upper = 0;
    std::vector<Totals> data;
    void allocate(int max_vertices) {
        lower = -2*max_vertices;
        upper = 4*max_vertices;
        data.resize((upper-lower+1)*20);
    }
    Totals& at(int surplus,int right,int parity) {
        return data[((surplus-lower)*4+right)*5+parity];
    }
};

std::string decimal(Count n) {
    std::string result;
    do {result.push_back('0'+n%10);n/=10;} while(n);
    std::reverse(result.begin(),result.end());
    return result;
}

void census(const std::vector<Star>& words,int max_star_pent,int highest_p) {
    int max_j = 5*highest_p;
    std::vector<std::array<Coefficients,25>> coeff(max_j+1);
    for(int j=0;j<=max_j;j++)
        for(int h=0;2*j+5*h<=120;h++)
            coeff[j][h].allocate(j+h);
    coeff[0][0].at(0,0,0).profiles=1;
    for(auto s:words) {
        if(s.pent>max_star_pent) continue;
        for(int j=0;j+s.pent<=max_j;j++) {
            for(int h=0;2*(j+s.pent)+5*(h+s.charge)<=120;h++) {
                auto& old=coeff[j][h];auto& next=coeff[j+s.pent][h+s.charge];
                for(int g=old.lower;g<=old.upper;g++) {
                    for(int r=0;r<4;r++) {
                        for(int b=0;b<5;b++) {
                            const auto& cur=old.at(g,r,b);
                            if(!cur.profiles) continue;
                            // Track 0, 1, 2, odd >=3, or even >=4 obtuse corners.
                            int nb=b+s.obtuse;
                            if(nb>4)nb=(nb%2)?3:4;
                            auto& dest=next.at(g+s.surplus,(r+s.right)%4,nb);
                            dest.profiles+=cur.profiles;
                            dest.obtuse+=cur.obtuse+cur.profiles*s.obtuse;
                        }
                    }
                }
            }
        }
    }
    for(int p=0;p<=highest_p;p++) {
        if(p==1 && max_star_pent!=1) continue;
        if(p==2 && max_star_pent!=2) continue;
        if(max_star_pent<3 && p!=max_star_pent)continue;
        auto& cell=coeff[5*p][24-2*p];
        Count weighted=0,grouped=0;
        for(int g=0;g<=cell.upper;g++) {
            auto v=cell.at(g,0,4);
            grouped+=v.profiles;
            if(g%3 && v.profiles)throw std::logic_error("Euler congruence failed");
            weighted+=v.obtuse/2-v.profiles;
        }
        std::cout<<p<<' '<<decimal(weighted)<<' '<<decimal(grouped)<<'\n';
    }
}
// Cross-check a particular inventory by direct coefficient extraction. This
// uses the full vector (vertices, pentagon corners, charge, right, obtuse).
Count fixed(const std::vector<Star>& stars,int t,int rect,int oblique,int pent){
    int v=2+(t+2*(rect+oblique)+3*pent)/2;
    int J=5*pent,H=24-2*pent,R=4*rect,B=2*oblique;
    if((t+3*pent)%2 || H<0 || pent<0) return 0;
    size_t sh=B+1, sj=sh*(R+1), sv=sj*(H+1), plane=sv*(J+1);
    std::vector<uint64_t> w(plane*(v+1));
    w[0]=1;
    for(auto s:stars){
        if(s.pent>pent)continue;
        size_t shift=plane+sv*s.pent+sj*s.charge+sh*s.right+s.obtuse;
        for(int z=1;z<=v;z++)
          for(int j=s.pent;j<=std::min(J,3*z);j++)
            for(int h=s.charge;h<=std::min(H,6*z);h++){
                if(z>j+h) continue;
                for(int r=s.right;r<=std::min(R,3*z);r++)
                  for(int b=s.obtuse;b<=std::min(B,2*z);b++){
                    auto at=plane*z+sv*j+sj*h+sh*r+b;
                    uint64_t prev=w[at-shift],cur=w[at];
                    if(cur+prev<cur)throw std::overflow_error("fixed profile counter");
                    w[at]=cur+prev;
                  }
            }
    }
    return w.back();
}
// Independent small-p check, directly enumerate ordinary-star multisets.
void ordinary(const std::vector<Star>& stars,size_t i,int charge,int right,int b,int g,Count& total){
    if(charge==24){
        if(right%4==0 && b>=4 && b%2==0 && g>=0 && g%3==0)
            total+=b/2-1;
        return;
    }
    if(i==stars.size())return;
    auto s=stars[i];
    for(;charge<=24;charge+=s.charge,right+=s.right,b+=s.obtuse,g+=s.surplus)
        ordinary(stars,i+1,charge,right,b,g,total);
}
int main(int argc,char** argv) {
    std::vector<Star> inputs;
    Star s;
    while(std::cin>>s.pent>>s.charge>>s.surplus>>s.right>>s.obtuse) {
        if(s.surplus>4*(s.pent+s.charge) || s.surplus < -2*(s.pent+s.charge) || s.pent+s.charge<1)
            throw std::logic_error("invalid star bounds");
        inputs.push_back(s);
    }
    if(inputs.empty())return 1;
    if(argc==2 && std::string(argv[1])=="--ordinary"){
        std::vector<Star> selected;
        for(auto s:inputs) if(s.pent==0)selected.push_back(s);
        Count total=0;
        ordinary(selected,0,0,0,0,0,total);
        std::cout<<decimal(total)<<'\n';
        return 0;
    }
    if(argc==5){
        std::cout<<decimal(fixed(inputs,std::stoi(argv[1]),std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4])))<<'\n';
        return 0;
    }
    census(inputs,1,1);census(inputs,2,2);census(inputs,3,12);
}
