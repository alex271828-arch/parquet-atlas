// Offline sample of independent queue entries from Parquet Queue Sweeper 1.5.
// c++ -std=c++17 -O3 -pthread -I/opt/parquet-queue-sweeper-1.5 $(pkg-config --cflags flint) five_replay.cpp -lflint $(pkg-config --libs flint gmp) -o five_replay
// ./five_replay jobs.txt 2048 32 [--skip-children] > sample.csv
// Each input line is id phase coloring imported checkpoint_hex.
// The limit counts callbacks to solve and color, excluding all filter trials.
// Counts of candidates are distinct within a single slice only.
// If FIVE_CHILDREN is set, write the already screened continuations to
// this new file as parent id, zero-based donation index, color flag, hex.
// Optional FIVE_LENGTH_INTERVAL tests the existing exact length solver
// after each additional block of this many faces during topology growth.
#include <ctime>
#include <iostream>
#define PP_COMPACT_RUNNER
#define PP_BUILD_ID "five-offline-replay"
#define main five_search_cli
#include "pp_search.cpp"
#undef main
#include "compact/queue_filter.hpp"

struct Fragment {
    St state;
    bool coloring;
};

struct Sample {
    int limit, visits = 0, donated = 0;
    bool screen_children;
    deque<Fragment> pending;
    unordered_set<string> candidates;
};
static thread_local Sample *active_sample;
static ofstream child_file;
static mutex child_mutex;
static bool export_children = false;
static int length_interval = 0;
static thread_local int initial_faces, length_tests, length_rejects;
static void save_fragment(long long parent,int index,const Fragment &f) {
    checkpoint::Bytes data;
    checkpoint::encode(data,f.state);
    static const char digits[]="0123456789abcdef";
    string payload;
    payload.reserve(data.size()*2);
    for (uint8_t c:data) {
        payload.push_back(digits[c>>4]);
        payload.push_back(digits[c&15]);
    }
    lock_guard<mutex> lock(child_mutex);
    child_file<<parent<<" "<<index<<" "<<f.coloring<<" "<<payload<<"\n";
}
static bool sched_pause(const St &s, const uint8_t *domains) {
    if (!active_sample) return queue_bounded::on_visit();
    auto &a = *active_sample;
    if (a.visits < a.limit) {
        ++a.visits;
        if (length_interval && !domains && s.nf>initial_faces &&
            (s.nf-initial_faces)%length_interval==0) {
            ++length_tests;
            if (positive_metric::verdict(s)==positive_metric::Result::impossible) {
                ++length_rejects;
                return true;
            }
        }
        return false;
    }
    ++a.donated;
    // Screen only after the recursion unwinds. A filter may call solve()
    // itself, which reuses thread-local scratch space at the same depths.
    if (a.screen_children) {
        a.pending.push_back({s, domains != nullptr});
        if (domains) copy_n(domains, s.nf, a.pending.back().state.domains);
    }
    return true;
}
static void sched_record(const St &s) {
    if (!active_sample) queue_bounded::on_candidate();
    else active_sample->candidates.insert(canon(s));
}

// Follow compact/scheduler.cpp Slice::run for both types of suspension.
static void resume(St &s, bool coloring, bool imported, Ctx &counts) {
    if (!coloring) {
        if (!imported || delayed::settle_patch(s)) solve(s, counts);
        return;
    }
    int members[MD][5], mc[MD]{};
    for (int d = 0; d < s.nd; ++d) members[s.vcl[d]][mc[s.vcl[d]]++] = d;
    delayed::Patch patch(s,members,mc);
    vector<delayed::Symmetry> symmetries;
    if (!delayed::least_root(s,patch,symmetries)) throw runtime_error("invalid marking root");
    delayed::Domains dom{};
    copy_n(s.domains,s.nf,dom.begin());
    delayed::color(s,patch,dom,symmetries,counts);
}
static uint64_t cpu_us() {
    timespec t{};
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t)) throw runtime_error("thread clock");
    return uint64_t(t.tv_sec)*1000000+t.tv_nsec/1000;
}
static string replay(const string &line, int limit, bool screen_children) {
    istringstream in(line);
    long long id;
    int phase,mark,imported;
    if (!(in >> id >> phase >> mark >> imported) || id<0 || phase<0 || phase>4 ||
        (mark & ~1) || (imported & ~1)) throw runtime_error("invalid sample header");
    checkpoint::Bytes bytes;
    char hi,lo;
    auto digit=[](char c) {
        if ('0'<=c && c<='9') return c-'0';
        if ('a'<=c && c<='f') return c-'a'+10;
        throw runtime_error("invalid hex digit");
    };
    while (in >> hi) {
        if (!(in >> lo)) throw runtime_error("truncated hex");
        bytes.push_back(16*digit(hi)+digit(lo));
    }
    size_t pos=0;
    St s=checkpoint::decode(bytes,pos,checkpoint::Options{"TRAZP",{},1});
    if (pos!=bytes.size()) throw runtime_error("trailing checkpoint bytes");
    int t=count(s.ft,s.ft+s.nf,'T'), q=count(s.ft,s.ft+s.nf,'Q'), p=s.np;
    if (t+q+p!=s.nf) throw runtime_error("invalid face counts");
    const bool approved=phase==2 || phase==4;
    const auto t0=cpu_us();
    auto verdict=approved ? queue_filter::Reason::keep : queue_filter::check(s,mark,imported);
    auto t1=cpu_us();
    Sample a{limit,0,0,screen_children,{},{}};
    Ctx counts{"TRAZP",{},nullptr,0};
    const bool keep=verdict==queue_filter::Reason::keep;
    initial_faces=s.nf;
    length_tests=length_rejects=0;
    if (keep) {
        active_sample=&a;
        resume(s,mark,imported,counts);
        active_sample=nullptr;
    }
    auto t2=cpu_us();
    if (counts.nodes+counts.labeled_nodes+length_rejects!=uint64_t(a.visits))
        throw runtime_error("visit count mismatch");
    int survivors=screen_children || !a.donated ? 0 : -1;
    int child=0;
    for (const auto &f:a.pending) {
        if (queue_filter::check(f.state,f.coloring,false)==queue_filter::Reason::keep) {
            ++survivors;
            if (export_children) save_fragment(id,child,f);
        }
        ++child;
    }
    auto t3=cpu_us();
    ostringstream out;
    out << id << ',' << phase << ',' << mark << ',' << imported << ',' << s.nf << ','
        << t << ',' << q << ',' << p << ','
        << (!keep ? "rejected" : a.donated ? "cut" : "finished") << ','
        << (approved ? "approved" : queue_filter::reason_name(verdict)) << ','
        << a.visits << ',' << counts.nodes << ',' << counts.labeled_nodes << ','
        << a.donated << ',' << survivors << ',' << a.candidates.size() << ','
        << t1-t0 << ',' << t2-t1 << ',' << t3-t2;
    if (length_interval) out<<','<<length_tests<<','<<length_rejects;
    return out.str();
}

int main(int argc, char **argv) try {
    if (argc<4 || argc>5 || (argc==5 && string(argv[4])!="--skip-children"))
        throw runtime_error("usage: five_replay JOBS NODE_LIMIT WORKERS [--skip-children]");
    int limit=checkpoint::integer(argv[2],1,INT_MAX), workers=checkpoint::integer(argv[3],1,256);
    ifstream input(argv[1]);
    if (!input) throw runtime_error("cannot open sample");
    if (const char *arg=getenv("FIVE_LENGTH_INTERVAL"))
        length_interval=checkpoint::integer(arg,1,MF);
    if (const char *out=getenv("FIVE_CHILDREN")) {
        if (argc!=4 || ifstream(out)) throw runtime_error("expected a fresh child file and enabled checks");
        child_file.exceptions(ios::failbit | ios::badbit);
        child_file.open(out);
        export_children=true;
    }
    search_strategy=SearchStrategy::delayed;
    defer_labels=true;
    search_face_limit=MF;
    delayed::configure("TRAZP");
    mutex gate;
    exception_ptr error;
    cout << "id,phase,coloring,imported,nf,T,Q,P,status,filter,visits,nodes,label_nodes,"
            "donated,child_survivors,candidates,filter_us,search_us,children_us";
    if (length_interval) cout<<",length_tests,length_rejects";
    cout<<'\n';
    auto worker=[&]() {
        try {
            for (string line;;) {
                {
                    lock_guard<mutex> lock(gate);
                    if (error || !getline(input,line)) return;
                }
                auto result=replay(line,limit,argc==4);
                lock_guard<mutex> lock(gate);
                cout << result << endl;
            }
        } catch (...) {
            lock_guard<mutex> lock(gate);
            if (!error) error=current_exception();
        }
    };
    vector<thread> threads;
    for (int i=0;i<workers;++i) threads.emplace_back(worker);
    for (auto &t:threads) t.join();
    if (error) rethrow_exception(error);
    if (export_children) child_file.close();
    if (input.bad() || !cout) throw runtime_error("input or output error");
    return 0;
} catch (const exception &e) {
    cerr << e.what() << endl;
    return 1;
}
