// Lower-bound total vertex defect for a pass-5 body reaching a given layer.
// c++ -O3 -std=c++17 research/parquet_c5_layer_bound.cpp -o /tmp/c5-depth
// /tmp/c5-depth 12 13 14 15 16
// /tmp/c5-depth --h82-rim-width 10 10 11 12 13
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <string>
#include <stdexcept>
#include <vector>

namespace {
constexpr int max_points = 60;
constexpr int infinite = 10000;
enum Type { root, three, four, five, large, far_five, type_count };
using Table = std::array<std::array<int,max_points+1>,type_count>;

Table empty_table() {
    Table a{};
    for (auto &row : a) row.fill(infinite);
    return a;
}

// Group vertices by distance from the root pentagon in the cofacial vertex
// graph. Keep levels 0..d-2, merging all more distant vertices in level d-1.
// If some face is at face-touch distance >=d, the last group contains that
// whole face. A three-vertex last group thus consists of an actual triangle.
// A three-vertex intermediate level separates the 3-connected map; in every
// triangulation its vertices induce a separating triangle, hence all three
// sides are original edges. A pentagonal face meets such a triangle in <=2
// vertices. A pentagon distinct from the root also meets it in <=2 vertices.
// An intermediate level cannot be contained in a single face: after removing
// any subset of the vertices of that face, all vertices off it can still reach
// a maximizer of a perturbed exposing height strictly above its plane; each
// remaining vertex on the face has a neighbor off it. Thus a four-vertex
// intermediate level gives <=3 incidences per crossing pentagon, and no
// five-vertex intermediate level can contain a whole pentagon. A terminal
// group with four vertices contains a target face of size >=3, so any
// pentagon shares at most two with that face and one further group vertex.
constexpr int min_size[type_count] = {5,3,4,5,6,5};
constexpr int bridge_cap[type_count] = {2,2,3,4,4,4};
struct Flow {
    int here, next;
};
using Moves = std::array<std::array<std::vector<Flow>,type_count>,type_count>;

Moves bridges() {
    Moves moves;
    for (int t=0;t<type_count;++t) for (int v=three;v<type_count;++v) {
        for (int k=0;k<=12;++k) {
            const int lo=k*(5-bridge_cap[v]), hi=k*bridge_cap[t];
            for (int here=lo;here<=hi;++here)
                moves[t][v].push_back({here,5*k-here});
        }
    }
    return moves;
}

// Defect units are 6 degrees. With m=1,2,3 incident pentagons the smallest
// possible positive defect is respectively 2,4,6 units. With none it is 5.
// Consequently a level with c incidences costs >=2c+5 max(0,n-c).
int charge(int n,int c) {return 2*c+5*std::max(0,n-c);}
int level_cost(int type,int across,int lower_width) {
    if (type!=large && min_size[type]<lower_width) return infinite;
    int n=std::max(min_size[type],lower_width);
    if (type==root) across+=5; // the marked face itself
    int cost=charge(n,across);
    if(type==large || type==far_five) {
        // An entirely internal pentagon contributes five more incidences.
        // The piecewise-linear charge is minimized at c=n. Check the
        // two nearest integer pentagon counts, capped by the global limit.
        int below=std::clamp((n-across)/5,0,12);
        for(int j : {below,std::min(12,below+1)})
            cost=std::min(cost,charge(n,across+5*j));
    }
    return cost;
}

// On either side of a separating triangular section, each of its three
// vertices has at least one edge leaving the triangle into that side
// (3-connectivity), hence at least two sectors of that side. If b pentagon
// corners occur on the section on this side, their 108-degree angles add
// 48 degrees each to the basal 6*60 estimate for the six or more sectors.
// Disk Gauss-Bonnet gives the sum of defects STRICTLY inside that side as
// the sum of these boundary angles minus 180 degrees.
int cap_min(int b) {return 30+8*b;}

// last=0 means no intermediate three-vertex level. Otherwise pick the last
// such level. Prefix and suffix can be optimized independently at its crossing.
bool allowed(int d,int i,int t,int last) {
    if (i==0) return t==root;
    if (t==root) return false;
    if (i==d-1) return t!=five;
    if (t==far_five) return false;
    if (i==last) return t==three;
    return i<last || t!=three;
}

int bound_for_last(int d,int last,const Moves& moves,int rim_width) {
    auto width = [rim_width](int i) {return i==1 ? rim_width : 0;};
    Table suffix=empty_table();
    const int end=d-1;
    for(int t=three;t<type_count;++t)
        for(int p=0;p<=max_points;++p) suffix[t][p]=level_cost(t,p,width(end));
    for(int i=end-1;i>last;--i) {
        Table at=empty_table();
        for(int t=three;t<type_count;++t) if(allowed(d,i,t,last)) {
            for(int v=three;v<type_count;++v) if(allowed(d,i+1,v,last)) {
                for(auto flow:moves[t][v]) for(int p=0;p<=max_points;++p) {
                    const int c=level_cost(t,p+flow.here,width(i))+suffix[v][flow.next];
                    at[t][p]=std::min(at[t][p],c);
                }
            }
        }
        suffix=at;
    }

    Table prefix=empty_table();
    prefix[root][0]=0;
    int best=infinite;
    for(int i=0;i<=last;++i) {
        Table next=empty_table();
        for(int t=root;t<type_count;++t) if(allowed(d,i,t,last)) {
            for(int p=0;p<=max_points;++p) if(prefix[t][p]<infinite) {
                const int previous=t==three ? std::max(prefix[t][p],cap_min(p)) : prefix[t][p];
                for(int v=three;v<type_count;++v) if(allowed(d,i+1,v,last)) {
                    for(auto flow:moves[t][v]) {
                        if (i==0 && rim_width>0 && flow.here>0) continue;  // H82 has only 60-degree neighbors at the root
                        const int partial=previous+level_cost(t,p+flow.here,width(i));
                        if(i<last) next[v][flow.next]=std::min(next[v][flow.next],partial);
                        else {
                            int tail=suffix[v][flow.next];
                            if(t==three) tail=std::max(tail,cap_min(flow.here));
                            best=std::min(best,partial+tail);
                        }
                    }
                }
            }
        }
        prefix=next;
    }
    return best;
}
}

int main(int argc,char** argv) {
    const auto moves=bridges();
    int rim_width=0,first=1;
    if (argc>2 && std::string(argv[1])=="--h82-rim-width") {
        rim_width=std::stoi(argv[2]);
        if (rim_width<3 || rim_width>60) throw std::invalid_argument("rim width must be in [3,60]");
        first=3;
    }
    for(int k=first;k<argc;++k) {
        const int d=std::stoi(argv[k]);
        if(d<2||d>60)throw std::invalid_argument("depth must be in [2,60]");
        int best=infinite,best_last=-1;
        for(int last=0;last<=d-2;++last) {
            int n=bound_for_last(d,last,moves,rim_width);
            if(n<best) {best=n;best_last=last;}
        }
        std::cout<<"depth_at_least="<<d<<" minimum_charge="<<best<<" degrees="<<6*best
                 <<" last_three="<<best_last<<'\n';
    }
}
