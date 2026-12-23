#pragma once
#include <algorithm>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace canonical {
using namespace std;
using Cycle=vector<int>;
using Faces=vector<Cycle>;
inline Faces canon(Faces f){
    int nv=0,k=120;
    for(const auto &c:f){k=min(k,(int)c.size());for(int v:c)nv=max(nv,v+1);}
    Faces sig(nv);
    for(const auto &c:f)for(int v:c)sig[v].push_back(c.size());
    for(auto &c:sig)sort(c.begin(),c.end());
    Faces best,bestSig;
    for(int hand=0;hand<2;hand++){
        if(hand)for(auto &c:f)reverse(c.begin(),c.end());
        map<pair<int,int>,pair<int,int>> dart;
        for(int i=0;i<(int)f.size();i++)for(int j=0;j<(int)f[i].size();j++)
            dart[{f[i][j],f[i][(j+1)%f[i].size()]}]={i,j};
        for(int i=0;i<(int)f.size();i++)if((int)f[i].size()==k)for(int j=0;j<k;j++){
            Faces key;for(int h=0;h<k;h++)key.push_back(sig[f[i][(j+h)%k]]);
            if(!bestSig.empty() && bestSig<key)continue;
            if(bestSig!=key){bestSig=key;best.clear();}
            vector<pair<int,int>> queue={{i,j}};
            vector<char> used(f.size());used[i]=1;Cycle labels(nv,-1);int label=0;
            Faces ans;
            for(size_t q=0;q<queue.size();q++){
                auto [a,b]=queue[q];const auto &c=f[a];Cycle row;int n=c.size();
                for(int h=0;h<n;h++){
                    int u=c[(b+h)%n],v=c[(b+h+1)%n];
                    if(labels[u]<0)labels[u]=label++;
                    row.push_back(labels[u]);
                    auto other=dart.at({v,u});
                    if(!used[other.first]){used[other.first]=1;queue.push_back(other);}
                }
                ans.push_back(row);
            }
            if(ans.size()!=f.size())throw runtime_error("disconnected dual");
            if(best.empty()||ans<best)best=std::move(ans);
        }
    }
    return best;
}
inline void write(ostream &out, const Faces &f) {
    out << "[";
    for (size_t i=0; i<f.size(); ++i) {
        if (i) out << ",";
        out << "[";
        for (size_t j=0; j<f[i].size(); ++j) {
            if (j) out << ",";
            out << f[i][j];
        }
        out << "]";
    }
    out << "]";
}
}
