// Read the correlated H82 first-row typings. Detect coarse parents whose every
// typing fails the shared-length test immediately after mandatory boundary zips.
// Input: compressed 15-letter parent followed by 15 native slot choices, 0..3.
// c++ -O3 -std=c++17 research/parquet_c5_h82_full_branch_forced.cpp -o /tmp/h82-zips
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"
#include "parquet_c5_h82_outer_collar_zips.hpp"

struct ForcedCounts {
    unsigned total = 0;
    unsigned excluded = 0;
    unsigned largest_zip_count = 0;
};

int main(){
    load_words();
    h82::wedge_word={h82::word_id({3,3,3}),h82::word_id({3,6,3,6}),
                     h82::word_id({3,3,6,6}),h82::word_id({3,6,6,3})};
    h82::panel_z=h82::wedge_word[2];
    map<string,ForcedCounts> parents;
    string shape;
    while(cin>>shape){
        h82::Layer row;
        for(int& cell:row){
            int p,left,right;
            if(!(cin>>p>>left>>right))return 2;
            cell=16*(p!=0)+4*left+right;
        }
        auto& counts=parents[shape];
        ++counts.total;
        Graph g;
        h82::build(g,row);
        int zips=0;
        const bool initial=g.lengths_possible();
        const string status=zips::apply(g,zips);
        if(initial && zips>0 && status=="open" && !g.lengths_possible()){
            ++counts.excluded;
            counts.largest_zip_count=max(counts.largest_zip_count,unsigned(zips));
        }
    }
    cout<<"shape,first_typings,mandatory_zips_at_most\n";
    for(const auto &[shape,c]:parents)if(c.total==c.excluded)
        cout<<shape<<','<<c.total<<','<<c.largest_zip_count<<'\n';
}
