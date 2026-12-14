// Forced identifications on a simple rim. A pinched frontier stays undecided.
#pragma once
namespace zips {
inline bool cycles(const Graph &g, Ring &next, Ring &prev, Ring &open) {
    next.assign(61,-1);prev.assign(61,-1);open.clear();
    for(const auto &f:g.faces)for(size_t j=0;j<f.v.size();++j){
        int a=f.v[j],b=f.v[(j+1)%f.v.size()];if(g.dir[b][a])continue;
        if(next[a]>=0 || prev[b]>=0)return false;
        next[a]=b;prev[b]=a;open.push_back(a);
    }
    return true;
}
inline string apply(Graph &g,int &zip_count) {
    Ring next,prev,rim;
    for(;;){
        if(!cycles(g,next,prev,rim))return "pinched";
        int tip=-1;
        for(int v:rim)if(g.sum[v]>=300){tip=v;break;}
        if(tip<0)break;
        if(g.degree[tip]<3)return "angular";
        int a=next[tip],b=prev[tip];
        if(a==b)return "pinched";
        Graph replacement;
        for(const auto &f:g.faces){
            Ring cycle=f.v;for(int &x:cycle)if(x==b)x=a;
            uint64_t mask=0;for(int x:cycle)mask|=uint64_t(1)<<x;
            if(size_t(__builtin_popcountll(mask))!=cycle.size() || !replacement.intersects(cycle,mask))return "contact";
            replacement.push(cycle,f.word,mask);
        }
        g=std::move(replacement);++zip_count;
        for(int v=0;v<61;++v)if(g.degree[v]>5 || g.sum[v]>=360)return "angular";
    }
    return "open";
}
} // namespace zips
