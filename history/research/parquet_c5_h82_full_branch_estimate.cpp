// Depth-stratified, fixed-width samples of one quotient's complete DFS tree.
// Every retained particle at a given depth has the same inverse inclusion
// weight. The sum of a node statistic times this weight estimates its total.
// Expansion time comes from a separate DFS expansion with an empty child hook.
// Build the private header from the peeler before compilation:
// sed '/^int main(int argc,char\*\*argv)/,$d' research/parquet_c5_h82_full_branch.cpp > "$build/h82_peeler.hpp"
// c++ -O3 -std=c++17 -Iresearch -I"$build" research/parquet_c5_h82_full_branch_estimate.cpp -o "$build/estimate"
#include "h82_peeler.hpp"
#include <ctime>
#include <iomanip>

namespace {
struct Estimate {
    long double nodes=0, orbits=0, cpu=0;
};
Estimate measure(Grow &s,const Holes &initial_holes,const WordSets &initial_domains,int capacity) {
    std::vector<Grow::Particle> layer{{{},initial_holes,initial_domains,s.old}};
    long double weight=1;
    Estimate estimate;
    while(!layer.empty()){
        std::vector<Grow::Particle> children;
        std::uint64_t arrivals=0;
        std::clock_t expansion_time=0;
        s.child_hook={};
        auto collect=[&](const Holes& holes,int nv,const WordSets& d) {
            ++arrivals;
            auto slot=arrivals<=std::uint64_t(capacity)?arrivals-1:
                std::uniform_int_distribution<std::uint64_t>(0,arrivals-1)(s.rng);
            if(slot>=std::uint64_t(capacity))return;
            Grow::Particle child{std::vector<Face>(s.g.faces.begin()+16,s.g.faces.end()),holes,d,nv};
            if(slot==children.size())children.push_back(std::move(child));
            else children[slot]=std::move(child);
        };
        for(auto& state:layer){
            for(const auto &f:state.faces){
                s.g.push(f.v,f.word,f.mask);
                s.add_inc(s.g.faces.size()-1);
            }
            // This times the operations of an exhaustive DFS node, including
            // canonicalization at a leaf. State reconstruction and reservoir
            // sampling are outside the timed region.
            s.child_hook=[](const Holes&,int,const WordSets&){};
            std::clock_t start=std::clock();
            s.visit(state.holes,state.nv,state.words);
            expansion_time+=std::clock()-start;
            if(s.next_edge(state.holes).first<0)
                estimate.orbits+=weight*s.stabilizer()/s.sym.size();
            else{
                s.child_hook=collect;
                s.visit(state.holes,state.nv,state.words);
            }
            while(s.g.faces.size()>16)s.g.pop();
        }
        estimate.nodes+=weight*layer.size();
        estimate.cpu+=weight*expansion_time/CLOCKS_PER_SEC;
        if(arrivals)weight*=static_cast<long double>(arrivals)/children.size();
        layer=std::move(children);
    }
    s.child_hook={};
    return estimate;
}
}
int main() {
    tables();load_neighborhood_tables();
    std::string shape,masks,seed_path,first_rows;
    int capacity,repetitions;
    std::uint64_t seed;
    while(std::cin>>shape>>masks>>seed_path>>first_rows>>capacity>>repetitions>>seed){
        if(capacity<=0||repetitions<=0)return 2;
        setenv("H82_SEED_FILE",seed_path.c_str(),1);
        setenv("H82_FIRST_ROWS",first_rows.c_str(),1);
        Grow s;Holes holes;WordSets d{};
        s.global_counts=true;s.limit=UINT64_MAX;
        s.seed(shape,masks,d,holes);
        const bool live=s.propagate(d,holes,s.old)&&s.grams(d);
        for(int trial=0;trial<repetitions;++trial){
            s.rng.seed(seed+trial);
            Estimate r;
            if(live)r=measure(s,holes,d,capacity);
            std::cout<<std::setprecision(15)<<r.nodes<<' '<<r.orbits<<' '<<r.cpu<<'\n';
        }
        std::cout.flush();
    }
}
