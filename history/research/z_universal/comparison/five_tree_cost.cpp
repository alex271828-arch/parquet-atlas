// Time the old delayed topology tree from empty input, with two choices
// of root. No saved queue, disk bank, maps or catalogue input.
// This is a size estimator, not the production certificate generator.
// For small bounded tests use --control to check both complete map sets.
#include <ctime>
#include <iomanip>
#include <iostream>
#include <random>
#define PP_COMPACT_RUNNER
#define PP_BUILD_ID "five-tree-cost"
#define main five_search_cli
#include "pp_search.cpp"
#undef main
#ifdef FIVE_EARLY_SCREEN
#include "compact/queue_filter.hpp"
// Same tests and order as queue_filter::check, excluding the saved list
// of forbidden disks. Test topology nodes only, using the native root.
static bool keeps(const St &s) {
    using namespace queue_filter;
    St settled=s,fixed=s,strongest=s;
    return delayed::settle_patch(settled)
        && delayed::settle_patch<delayed::SettleMode::fixed18>(fixed)
        && next_supported(settled) && all_rim(settled)
        && fixed_point(strongest) && split_supported(s,false)
        && !queue_gram::rejects(strongest,strongest.domains)
        && !queue_bounded::empty(s,false,false)
        && deep_checks(s,false,false)==Reason::keep
        && !queue_folds::impossible(s)
        && !queue_rim_lookahead::impossible(s);
}
#endif

static thread_local set<string> found;
static bool sched_pause(const St &,const uint8_t *) {
#ifdef FIVE_EARLY_SCREEN
    if (queue_bounded::visits) return queue_bounded::on_visit();
#endif
    return false;
}
static void sched_record(const St &s) {
#ifdef FIVE_EARLY_SCREEN
    if (queue_bounded::visits) queue_bounded::on_candidate();
#endif
    if (find(s.ft,s.ft+s.nf,'Z')!=s.ft+s.nf) found.insert(canon(s));
}

namespace probe {
// For each Z there are exactly two flags to compare. Start at an acute
// end of its long base and proceed to the other end. The other flag
// reverses the orientation. Choose largest degree, then least incident
// size word, then least BFS code. A known smaller prefix suffices.
static bool keep_root(St &s, bool &changed) {
    int degree[MD]{};
    bool open[MD]{};
    for (int d=0;d<s.nd;++d) {
        int v=s.vcl[d];
        ++degree[v];
        open[v]|=s.twin[d]<0 || s.twin[s.dprev[d]]<0;
    }
    if (open[s.vcl[0]]) return true;
    const int n=degree[s.vcl[0]], target=delayed::signature(s,0,n,false);
    int ref[MD*2];
    const int limit=delayed::code_prefix(s,0,false,ref,s.nd*2,true);
    auto smaller=[&](int d,bool mirror) {
        int corner=mirror?s.dnext[d]:d;
        int v=s.vcl[corner];
        if (degree[v]!=n) return degree[v]>n;
        if (open[v]) return false;
        int sig=delayed::signature(s,corner,n,mirror);
        if (sig!=target) return sig<target;
        return delayed::code_prefix(s,d,mirror,ref,limit,false)<0;
    };
    for (int f=0,base=0;f<s.nf;base+=face_n(s.ft[f++])) {
        for (unsigned z=s.domains[f]&120; z;z&=z-1) {
            int k=__builtin_ctz(z);
            // corner j has angle Z[(j+rotation(k)) mod 4].
            int d=base+(4-delayed::rotation(k))%4;
            if (smaller(d,false) || smaller(d,true)) {
                s.domains[f]&=~(1<<k);
                if (!s.domains[f]) return false;
                changed=true;
            }
        }
    }
    return true;
}

static bool admit(St &s) {
    bool changed;
    do {
        if (!delayed::settle_patch<delayed::SettleMode::unrooted>(s)) return false;
        changed=false;
        if (!keep_root(s,changed)) return false;
    } while(changed);
    return true;
}

static vector<St> seeds(bool anchor) {
    if (!anchor) return search_roots("TRAZP");
    St s{};
    delayed::add(s,'Q');
    s.domains[0]=1u<<3;
    return {s};
}

template<class Emit>
static bool children(const St &s,bool anchor, Emit emit) {
    St t;
    if (!anchor) return delayed::expand(s,t,emit);
    const int d=delayed::pick_delayed(s);
    if (d<0) return false;
    short partners[MD];
    const int count=delayed::gluing_partners(s,d,partners);
    if (count<0) return true;
    auto link=[&](int e) {
        if (glue(t,d,e) && admit(t)) emit(t);
    };
    for (int j=0;j<count;++j) {
        t=s; link(partners[j]);
    }
    if (s.nf<search_face_limit) for (char kind:delayed::alphabet) {
        if ((kind=='P' && s.np==12) || s.nd+face_n(kind)>MD) continue;
        t=s; link(delayed::add(t,kind));
    }
    return true;
}

static void control(const St &s,bool anchor,Ctx &c,int depth=0) {
    ++c.nodes;
#ifdef FIVE_EARLY_SCREEN
    if (anchor && depth && depth%FIVE_EARLY_SCREEN==0 && !keeps(s)) return;
    const bool zroot=false;
#else
    const bool zroot=anchor;
#endif
    if (children(s,zroot,[&](const St &t){control(t,anchor,c,depth+1);})) return;
    if (!is_sphere(s)) return;
    if (!zroot) {
        delayed::record(s,c);
    } else {
        int members[MD][5], mc[MD]{};
        for(int d=0;d<s.nd;++d) members[s.vcl[d]][mc[s.vcl[d]]++]=d;
        delayed::Patch p(s,members,mc);
        delayed::Domains dom{};
        copy_n(s.domains,s.nf,dom.begin());
        delayed::color(s,p,dom,{},c);
    }
}

static double cpu() {
    timespec t;
    if(clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t)) throw runtime_error("clock");
    return t.tv_sec+1e-9*t.tv_nsec;
}

static bool use_z_root(bool alternative) {
#ifdef FIVE_EARLY_SCREEN
    return false;
#else
    return alternative;
#endif
}
static string mode_name(bool alternative) {
    if (!alternative) return "native";
#ifdef FIVE_EARLY_SCREEN
    return "screen"+to_string(FIVE_EARLY_SCREEN);
#else
    return "Z";
#endif
}
static string trial(bool alternative,int width,uint64_t seed) {
    const bool anchor=use_z_root(alternative);
    mt19937_64 rng(seed);
    vector<St> current=seeds(anchor), pending;
    pending.reserve(width);
    current.reserve(width);
    long double weight=1, nodes=0, seconds=0;
    int visited=0, saturated=0, depth=0;
    stringstream levels;
    while (!current.empty()) {
        size_t generated=0;
        pending.clear();
        auto sample=[&](const St &t) {
            if (generated++<size_t(width)) pending.push_back(t);
            else {
                auto pos=uniform_int_distribution<size_t>(0,generated-1)(rng);
                if (pos<size_t(width)) pending[pos]=t;
            }
        };
        auto t0=cpu();
        for(const St &s:current) {
#ifdef FIVE_EARLY_SCREEN
            if (alternative && depth && depth%FIVE_EARLY_SCREEN==0 && !keeps(s)) continue;
#endif
            children(s,anchor,sample);
        }
        double elapsed=cpu()-t0;
        seconds+=weight*elapsed;
        nodes+=weight*current.size();
        visited+=current.size();
        if (generated>size_t(width)) ++saturated;
        if (++depth>MD) throw runtime_error("depth exceeded");
        if (depth>1) levels<<' ';
        levels<<current.size()<<'/'<<generated;
        current.swap(pending);
        if (!current.empty()) weight*=static_cast<long double>(generated)/current.size();
    }
    ostringstream out;
    out<<setprecision(15)<<mode_name(alternative)<<','<<seed<<','<<width<<','<<search_face_limit
       <<','<<depth<<','<<saturated<<','<<visited<<','<<nodes<<','<<seconds<<','<<levels.str();
    return out.str();
}
}

int main(int argc,char **argv) {
    if (argc!=6 && argc!=3) throw invalid_argument("LIMIT WIDTH PAIRS THREADS SEED or LIMIT --control");
    defer_labels=true;
    search_strategy=SearchStrategy::delayed;
    search_face_limit=checkpoint::integer(argv[1],4,MF);
    delayed::configure("TRAZP");
    if (argc==3) {
        if (string(argv[2])!="--control" || search_face_limit>18) throw invalid_argument("control");
        set<string> ref;
        for(bool anchor:{false,true}) {
            found.clear();
            Ctx c{"TRAZP",{},nullptr,0};
            for (const St &s:probe::seeds(probe::use_z_root(anchor))) probe::control(s,anchor,c);
            cout<<probe::mode_name(anchor)<<" nodes "<<c.nodes<<" Z candidates "<<found.size()<<endl;
            if (!anchor) ref=found;
            else if (found!=ref) throw runtime_error("control maps differ");
        }
        cout<<"Z candidate keys agree through "<<search_face_limit<<" faces\n";
        return 0;
    }
    int width=checkpoint::integer(argv[2],3,65536);
    int pairs=checkpoint::integer(argv[3],1,10000);
    int workers=checkpoint::integer(argv[4],1,128);
    uint64_t seed=stoull(argv[5]);
    cout<<"mode,seed,width,limit,depth,saturated,visited,nodes,cpu_seconds,levels"<<endl;
    atomic<int> next{0};
    mutex gate;
    auto run=[&] {
        int id;
        while ((id=next++)<2*pairs) {
            string result=probe::trial(id%2,width,seed+id);
            lock_guard<mutex> lock(gate);
            cout<<result<<endl;
        }
    };
    vector<thread> pool;
    for(int i=0;i<workers;++i) pool.emplace_back(run);
    for(auto &t:pool) t.join();
}
