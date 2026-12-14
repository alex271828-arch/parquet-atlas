// Queue diagnostic. A row of the joint table surrounds an entire vertex.
// At an open chain, the missing sectors can follow the last known one.
// An edge has one cosine domain and a quadrilateral one marking domain.
#pragma once
#include <array>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>

namespace joint_links {
using Bits = unsigned __int128;
using Box = std::array<Bits,5>;
struct Word {
    int n;
    int label[5];
    std::vector<Box> boxes;
};
struct Tables {
    std::vector<Word> words;
    int allow[4][128]{}, support[4][16]{};
    explicit Tables(const char *path) {
        std::ifstream file(path);
        int count;
        if (!(file>>count) || count<1) throw std::runtime_error("empty joint table");
        for (int i=0;i<count;++i) {
            std::string w;
            int n;
            if (!(file>>w>>n) || n<=0 || w.size()<3 || w.size()>5)
                throw std::runtime_error("invalid chart");
            auto &r=words.emplace_back();
            r.n=int(w.size());
            for (int k=0;k<r.n;++k) r.label[k]=1<<(w[k]-'3');
            r.boxes.resize(n);
            for (auto &b:r.boxes) for (int k=0;k<r.n;++k) {
                uint64_t hi,lo;
                if (!(file>>hi>>lo)) throw std::runtime_error("missing box");
                b[k]=(Bits(hi)<<64)|lo;
            }
        }
        const std::string markings[]={"4444","3636","6363","3366","3663","6633","6336"};
        for(int k=0;k<4;++k) for(int i=0;i<7;++i) {
            int angle=1<<(markings[i][k]-'3');
            for(int j=1;j<128;++j) if (j&(1<<i)) allow[k][j]|=angle;
            for(int j=1;j<16;++j) if (j&angle) support[k][j]|=1<<i;
        }
    }
};
struct Link {
    int n=0,d[5]{},ray[6]{};
    bool closed=false;
};

template<class State>
bool feasible(const State &s, const Tables &tab, uint8_t *domain) {
    int first[300],base[92],size[300]{},ends[300]{};
    Bits edge[300];
    std::fill_n(edge,s.nd,~Bits(0));
    for (int d=0;d<s.nd;++d) {
        const int v=s.vcl[d];
        if (!size[v]++) first[v]=d;
        if (s.twin[d]<0) {first[v]=d; ++ends[v];}
        if (d==0 || s.dface[d]!=s.dface[d-1]) base[s.dface[d]]=d;
    }
    auto ray=[&](int d) {return s.twin[d]<0 ? d : std::min(d,int(s.twin[d]));};
    Link links[300];
    int count=0;
    for (int v=0;v<s.nd;++v) {
        // Disconnected fragments of a link and isolated corners are left
        // unrestricted. This weakens the test safely.
        if (size[v]<2 || size[v]>5 || ends[v]>1) continue;
        Link &b=links[count];
        int d=first[v];
        b.closed=ends[v]==0;
        bool valid=true;
        for(int j=0;j<size[v];++j) {
            if (d<0 || s.vcl[d]!=v || (j && d==first[v])) {valid=false;break;}
            b.d[j]=d; b.ray[j]=ray(d);
            d=s.twin[s.dprev[d]];
        }
        if (!valid || d!=(b.closed?first[v]:-1)) continue;
        b.n=size[v];
        if (!b.closed) b.ray[b.n]=ray(s.dprev[b.d[b.n-1]]);
        ++count;
    }
    bool changed=true;
    while (changed) {
        changed=false;
        for(int k=0;k<count;++k) {
            const auto &v=links[k];
            int n=v.n, m=n+!v.closed;
            int angles[5],keep[5]{};
            Bits in[6],out[6]{};
            for (int j=0;j<n;++j) {
                int d=v.d[j], f=s.dface[d];
                angles[j]=s.ft[f]=='T'?1:s.ft[f]=='P'?4:tab.allow[d-base[f]][domain[f]];
            }
            for(int j=0;j<m;++j) in[j]=edge[v.ray[j]];
            for(const auto &w:tab.words) {
                if (w.n<n || (v.closed && w.n!=n)) continue;
                int i=0;
                while (i<n && (w.label[i]&angles[i])) ++i;
                if(i!=n) continue;
                bool supported=false;
                for(const auto &box:w.boxes) {
                    // With no extra sector the two ends become one ray.
                    if (m>w.n && !(box[0]&in[0]&in[n])) continue;
                    int j=0;
                    while(j<m && (in[j]&box[j==w.n?0:j])) ++j;
                    if (j<m) continue;
                    supported=true;
                    for(int a=0;a<m;++a) out[a]|=in[a]&box[a==w.n?0:a];
                }
                if (supported) for(int j=0;j<n;++j) keep[j]|=w.label[j];
            }
            for(int j=0;j<m;++j) {
                Bits &e=edge[v.ray[j]];
                Bits next=e&out[j];
                if (!next) return false;
                changed|=(next!=e);
                e=next;
            }
            for(int j=0;j<n;++j) {
                int d=v.d[j], f=s.dface[d];
                if (s.ft[f]!='Q') continue;
                int next=domain[f]&tab.support[d-base[f]][keep[j]];
                if(!next) return false;
                changed|=(next!=domain[f]);
                domain[f]=next;
            }
        }
    }
    return true;
}
} // namespace joint_links
