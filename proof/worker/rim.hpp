// Pairing old stubs cuts a disk into two disks of known defect.
namespace rim {
inline bool payment(int K, int slots) {
    return K==0 ? slots%2==0 : slots>=3 && K>0 && K!=6 && K!=18;
}
inline bool chord(const Work &a, int x, int y) {
    if (a.hole[x]!=a.hole[y] || x==y) return false;
    if (a.pos[x]>a.pos[y]) swap(x,y);
    int j=a.hole[x], n=a.pos[y]-a.pos[x]-1;
    int K=180+a.before[y]-a.before[x];
    return payment(K,n) && payment(a.deg[j]-K,a.width[j]-n-2);
}
inline bool legal(const Prefix &q) {
    int least = marked ? 0 : root_family;
    return q.family >= least || q.max_extension_family >= least;
}
inline bool common(const Mask &a,const Mask &b) {
    return (a.b[0]&b.b[0]) | (a.b[1]&b.b[1]) | (a.b[2]&b.b[2]);
}
inline bool empty(const Mask &a) {return !(a.b[0]|a.b[1]|a.b[2]);}
inline void merge(Mask &a,const Mask &b) {for(int i=0;i<3;++i) a.b[i]|=b.b[i];}

// Remember the possible marked word at the opposite endpoint.
struct Domains {
    Mask fresh[max_darts], old[max_darts], all[max_darts];
    bool start(const State &s,const Work &a,int x) {
        auto &end=trie[a.end_path[x]], &beg=trie[a.start_path[x]];
        int h=a.hole[x];
        for(int j=0;j<a.count;j++) {
            int y=a.unpaired[j];
            if ((a.cell[x]&a.cell[y]) && chord(a,x,y) && pairable(a,x,y))
                old[x].set(word[y]);
        }
        if (a.fresh[h]) {
            auto options=end.after & beg.before;
            for(int b=options.pop();b>=0;b=options.pop()) {
                if (!(s.allows(b) & extension(a,x,b))) continue;
                if (!legal(trie[end.extend[star[b].left]]) ||
                    !legal(trie[prepends[beg.prepend_index][b]])) continue;
                int K=a.deg[h]-6*price[b].need[1];
                if (K<0 || K==6 || K==18) continue;
                fresh[x].set(b);
            }
        }
        all[x]=fresh[x];
        merge(all[x],old[x]);
        return !empty(all[x]);
    }

    // The path x..y may close by xy, take one more corner,
    // or have distinct corners at its two ends.
    bool revise(const Work &a,int x,int y,bool &changed) {
        int p=a.start_path[x];
        Mask keepX,keepY,other=all[y];
        if (old[y].has(word[x]) && old[x].has(word[y]) &&
            all[x].has(word[y]) && all[y].has(word[x]) && terminal(trie[p])) {
            keepX.set(word[y]); keepY.set(word[x]);
        }
        for(int b=other.pop();b>=0;b=other.pop()) {
            int c=star[b].left;
            int q=trie[p].extend[c];
            if (!q || !legal(trie[q])) continue;
            Mask support=trie[q].before;
            if (terminal(trie[q])) support.set(c);
            if (common(support,all[x])) {
                keepY.set(b);
                merge(keepX,support);
            }
        }
        for(int k=0;k<3;k++) {
            if ((all[x].b[k]&~keepX.b[k]) || (all[y].b[k]&~keepY.b[k])) changed=true;
            all[x].b[k]&=keepX.b[k];
            all[y].b[k]&=keepY.b[k];
        }
        return !empty(all[x]) && !empty(all[y]);
    }
    bool compute(const State &s,const Work &a) {
        for(int i=0;i<a.count;++i) if (!start(s,a,a.unpaired[i])) return false;
        bool changed;
        do {
            changed=false;
            for(int i=0;i<a.count;++i) {
                int x=a.unpaired[i];
                if (!revise(a,x,a.succ[x],changed)) return false;
            }
        } while (changed);
        return true;
    }
};
}
