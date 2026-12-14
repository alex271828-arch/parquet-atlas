// A timing aid only. The worker never certifies exhaustion or emits maps.
// Use the unchanged node expansion, sampling its children at each depth.
#include <random>
#include <iomanip>
#include <ctime>
#define Z_BREADTH_SAMPLE
#define main serial_vertex_main
#include "vertex_growth.cpp"
#undef main

struct Entry {
    State s;
    int family;
    int16_t starts[max_vertices];
};
static vector<Entry> current_level, next_level;
static mt19937_64 rng;
static size_t width, seen;
static vector<Jobs> earlier;

// Uniform reservoir without replacement over ALL children of the sampled
// parents. Each gets weight parent_weight * seen/min(width,seen).
static void sample_child(const State &s) {
    if (!s.live)
        return;
    size_t pos = seen++;
    if (pos >= width)
        pos = uniform_int_distribution<size_t>(0,pos)(rng);
    if (pos >= width)
        return;
    auto &dest = next_level[pos];
    dest.s = s;
    dest.family = root_family;
    for (int v=0; v<s.vertex_count; ++v)
        dest.starts[v] = word[first_d[v]];
}

static double cpu() {
    timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t)) throw runtime_error("cpu clock");
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static void one(uint64_t seed) {
    rng.seed(seed);
    nodes = closed = weighted = cut = fold_rejects = 0;
    seen = 0;
    for (int f=0; f<int(earlier.size()); ++f) {
        root_family = f;
        State s;
        s.live = required[f];
        int starts[5], n=0;
        for (int w : root[f]) {
            s.pay(w);
            if (!s.live) break;
            starts[n++] = add(s,w);
        }
        if (!s.live) continue;
        for (int j=0;j<n;++j) link(s,starts[j],prev_d[starts[(j+1)%n]]);
        sample_child(s);
    }
    long double weight=1, estimate=0, seconds=0;
    int depth=0, sampled_levels=0;
    double start=cpu();
    while (seen) {
        const auto count = min(width,seen);
        if (seen>width) ++sampled_levels;
        weight *= (long double)seen/count;
        estimate += weight * count;
        swap(current_level,next_level);
        seen = 0;
        double begin=cpu();
        for (size_t i=0; i<count; ++i) {
            auto &entry=current_level[i];
            root_family=entry.family;
            lower=earlier[root_family];
            State restore;
            for (int v=0;v<entry.s.vertex_count;++v) add(restore,entry.starts[v]);
            if (restore.dart_count!=entry.s.dart_count) throw runtime_error("dart mismatch");
            visit(entry.s);
        }
        seconds += (cpu()-begin)*weight;
        if (++depth>max_darts) throw runtime_error("depth exceeds dart bound");
    }
    cout << setprecision(14) << seed << ' ' << nodes << ' ' << estimate << ' '
         << cpu()-start << ' ' << seconds << ' ' << depth << ' ' << sampled_levels << '\n';
}
int main(int argc, char **argv) {
    if (argc!=5) throw runtime_error("table width seed repetitions");
    read_data(argv[1]);
    width=stoull(argv[2]);
    auto seed=stoull(argv[3]);
    int trials=stoi(argv[4]);
    if (!batched || !width || trials<1) throw runtime_error("invalid sample configuration");
    Jobs prefix=~Jobs(0);
    for (int f=0; f<int(root.size()) && required[f]; ++f) {
        earlier.push_back(prefix);
        prefix &= required[f] | ~available[f];
    }
    if (earlier.empty()) throw runtime_error("empty root set");
    current_level.resize(width);
    next_level.resize(width);
    for (int j=0;j<trials;++j) one(seed+j);
}
