// Each worker owns its interval images, so the shared lookup is built only
// after every chunk has finished. The order of the committed groups is stable.
#include "software/c50-closure-search/overlap/reciprocal.cpp"
#include <thread>
extern "C" void make_images(const uint32_t* rows,int n,int d,int threads){
    start_images(d);
    threads=std::min(std::max(threads,1),std::max(n,1));
    std::vector<std::vector<ov::Image>> output(threads);
    std::vector<std::thread> workers;
    auto part=[&](int j){
        for(int i=n*j/threads;i<n*(j+1)/threads;i++)
            ov::images(rows+5*i,i,2,output[j]);
    };
    for(int j=1;j<threads;j++)workers.emplace_back(part,j);
    part(0);for(auto& w:workers)w.join();
    size_t count=0;for(auto& v:output)count+=v.size();ov::source.reserve(count);
    for(auto& v:output)for(auto& im:v)ov::source.push_back(std::move(im));
}

#include "contact_grouped.hpp"
