// Sound outer search on shared finite domains. Values in a closed bin can vary.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
#ifndef NBIN
#define NBIN 128
#endif
using Limb=uint64_t;
struct Bits{
    static constexpr int W=NBIN/64; array<Limb,W> b{};
    void set(int j){b[j/64]|=Limb(1)<<(j%64);}
    void reset(int j){b[j/64]&=~(Limb(1)<<(j%64));}
    bool has(int j)const{return (b[j/64]>>(j%64))&1;}
    int witness(Bits const& c)const{for(int i=0;i<W;i++)if(b[i]&c.b[i])return 64*i+__builtin_ctzll(b[i]&c.b[i]);return -1;}
    bool intersects(Bits const& c)const{for(int i=0;i<W;i++)if(b[i]&c.b[i])return true;return false;}
    int count()const{int n=0;for(auto v:b)n+=__builtin_popcountll(v);return n;}
};

#include "relations.hpp"
struct Rule{int table;array<int,3> v{};array<array<array<unsigned short,2>,NBIN>,3> witness{};};
vector<shared_ptr<Table>> tables;vector<Rule> rules;vector<vector<int>> watchers;
struct Affine{int ar;long long lo,hi;array<long long,8> coeflo{},coefhi{};array<int,8> v{};};
vector<Affine> affine;
pair<Wide,Wide> product_bounds(long long a,long long b,int i,int j){
    Wide x=2*i-NBIN,y=2*(j+1)-NBIN;
    return {min({a*x,a*y,b*x,b*y}),max({a*x,a*y,b*x,b*y})};
}
int budget,nodes,method; bool limited;
Bits supports(const Table&t,int i,Rule&r,const vector<Bits>&dom){
    int a=r.v[i],b=r.v[(i+1)%t.ar],c=r.v[(i+2)%t.ar];Bits result=dom[a];
    const Bits &B=dom[b],&C=dom[c];
    for(int g=0;g<Bits::W;g++)for(Limb xm=dom[a].b[g];xm;xm&=xm-1){
        int x=64*g+__builtin_ctzll(xm);bool ok=false;
        if(t.ar==2)ok=t.slices[i].support(x,B,a==b?x:-1)>=0;
        else {
            auto &wit=r.witness[i][x];
            // A stored pair is valid only if both values are still allowed and the tuple exists.
            if(B.has(wit[0])&&C.has(wit[1])&&t.slices[i].support(x*NBIN+wit[0],C,wit[1])>=0&&(a!=b||x==wit[0])&&(a!=c||x==wit[1])&&(b!=c||wit[0]==wit[1]))continue;
            for(int h=0;h<Bits::W&&!ok;h++)for(Limb ym=B.b[h];ym;ym&=ym-1){
            int y=64*h+__builtin_ctzll(ym);if(a==b&&x!=y)continue;
            int z=t.slices[i].support(x*NBIN+y,C,a==c?x:b==c?y:-1);
            if(z>=0){wit={static_cast<unsigned short>(y),static_cast<unsigned short>(z)};ok=true;break;}
        }
        }
        if(!ok)result.reset(x);
    }
    return result;
}
bool search(vector<Bits>dom,int altered,int depth){
    if(nodes>=budget){limited=true;return true;}
    ++nodes;deque<int>q;vector<bool>queued(rules.size()+affine.size());
    auto enqueue=[&](int k){if(!queued[k]){queued[k]=true;q.push_back(k);}};
    if(altered<0){for(int k=0;k<int(rules.size()+affine.size());k++)enqueue(k);}
    else for(int k:watchers[altered])enqueue(k);
    while(!q.empty()){
        int k=q.front();q.pop_front();queued[k]=false;if(k>=int(rules.size())){
            const auto& L=affine[k-rules.size()];
            array<Wide,8> ls{},rs{};
            Wide lo=Wide(L.lo)*NBIN,hi=Wide(L.hi)*NBIN;
            for(int j=0;j<L.ar;j++){
                const Bits &d=dom[L.v[j]];int first=0,last=NBIN-1;
                while(first<NBIN&&!d.has(first))++first;
                if(first==NBIN)return false;
                while(!d.has(last))--last;
                auto p=product_bounds(L.coeflo[j],L.coefhi[j],first,last);
                ls[j]=p.first;rs[j]=p.second;lo+=ls[j];hi+=rs[j];
            }
            if(lo>0||hi<0)return false;
            for(int j=0;j<L.ar;j++){
                Bits&d=dom[L.v[j]];bool changed=false;
                for(int i=0;i<NBIN;i++)if(d.has(i)){
                    auto p=product_bounds(L.coeflo[j],L.coefhi[j],i,i);
                    if(lo-ls[j]+p.first>0||hi-rs[j]+p.second<0){d.reset(i);changed=true;}
                }
                if(!d.count()) return false;
                if(changed)for(int next:watchers[L.v[j]])enqueue(next);
            }
            continue;
        }
        auto &r=rules[k];auto&t=*tables[r.table];
        for(int j=0;j<t.ar;j++){
            int x=r.v[j];Bits allowed=supports(t,j,r,dom);
            if(allowed.b==dom[x].b)continue;
            if(allowed.count()==0)return false;
            dom[x]=allowed;for(int other:watchers[x])enqueue(other);
        }
    }
    int at=-1;double best=0;
    for(int j=0;j<int(dom.size());j++){
        int n=dom[j].count();if(!n)return false;if(n==1)continue;
        double score=(1+watchers[j].size())/double(n);
        if(at<0||score>best){at=j;best=score;}
    }
    if(at<0)return true;
    Bits original=dom[at];int avail=original.count();
    // Keep both halves or all singleton alternatives; running out of budget retains.
    if(method==1||avail<=3){
        for(int j=0;j<NBIN;j++)if(original.has(j)){
            dom[at]={};dom[at].set(j);if(search(dom,at,depth+1))return true;
        }
    }else{
        Bits left{},right{};int count=0;for(int j=0;j<NBIN;j++)if(original.has(j))(++count<=avail/2?left:right).set(j);
        dom[at]=left;if(search(dom,at,depth+1))return true;
        dom[at]=right;if(search(dom,at,depth+1))return true;
    }
    return false;
}


// A worker owns one instance of each grid, with immutable shared geometry.
// No case decisions are cached. Instances called concurrently use separate threads.
#include <mutex>
#include <tuple>
using Key=array<int,4>;
struct Stored{ shared_ptr<Table> data; uint64_t last; };
map<Key,Stored> library;
uint64_t tick=0;
mutex solver_mutex;
extern "C" int network_search(const char* input,int allowance,int* work,int* was_limited){
    lock_guard<mutex> lock(solver_mutex);
    try{
        istringstream src(input);
        int table_count,nvars,nrules,npins,neq;
        if(!(src>>table_count>>nvars>>nrules>>npins>>neq)||nvars<1||allowance<1)return -1;
        tables.clear();rules.clear();affine.clear();watchers.assign(nvars,{});
        for(int i=0;i<table_count;++i){
            Key ns{};array<Iv,4> co{};
            for(int j=0;j<4;++j)src>>ns[j]>>co[j].lo>>co[j].hi;
            if(!src)return -1;
            auto& entry=library[ns];
            if(!entry.data)entry.data=make_shared<Table>(ns,co);
            entry.last=++tick;tables.push_back(entry.data);
        }
        // Discard unused geometry after switching to a different face alphabet.
        while(library.size()>24){
            auto victim=library.end();
            for(auto it=library.begin();it!=library.end();++it)
                if(it->second.data.use_count()==1&&(victim==library.end()||it->second.last<victim->second.last))victim=it;
            if(victim==library.end())break;
            library.erase(victim);
        }
        rules.resize(nrules);
        for(int i=0;i<nrules;++i){
            Rule& r=rules[i];src>>r.table;
            if(r.table<0||r.table>=table_count)return -1;
            for(int j=0;j<tables[r.table]->ar;++j){
                src>>r.v[j];if(r.v[j]<0||r.v[j]>=nvars)return -1;
                watchers[r.v[j]].push_back(i);
            }
        }
        vector<Bits> domains(nvars);for(auto&d:domains)d.b.fill(~Limb(0));
        for(int i=0;i<npins;++i){
            int var;src>>var;if(var<0||var>=nvars)return -1;
            for(auto& w:domains[var].b){Limb pin;src>>pin;w&=pin;}
        }
        affine.resize(neq);
        for(int i=0;i<neq;++i){
            auto& eq=affine[i];src>>eq.ar>>eq.lo>>eq.hi;
            if(eq.ar<0||eq.ar>8||eq.lo>eq.hi)return -1;
            for(int j=0;j<eq.ar;++j){
                src>>eq.v[j]>>eq.coeflo[j]>>eq.coefhi[j];
                if(eq.v[j]<0||eq.v[j]>=nvars||eq.coeflo[j]>eq.coefhi[j])return -1;
                watchers[eq.v[j]].push_back(nrules+i);
            }
        }
        if(!src)return -1;
        nodes=0;budget=allowance;method=0;limited=false;
        bool possible=search(domains,-1,0);
        *work=nodes;*was_limited=limited;return possible?0:1;
    }catch(...){return -1;}
}
