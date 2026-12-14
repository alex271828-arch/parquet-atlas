// Enumerate marked candidates by choosing exactly one shortest balanced cut
// on each bare host. AZ345_MIN_RIM=3 covers all hosts; default 7 isolates
// the critical V=10 exceptions.
#define main az345_grow_disk_main
#include "parquet_az345_disk.cpp"
#undef main
#include "parquet_az345_join_outer_shortcut.hpp"

namespace fixed_cut {
struct Mark {
    Ring labels;
    std::array<int, 13> sums{};
};
struct Stats {
    uint64_t raw = 0, cap_pairs = 0, rim_angle = 0, closed_tests = 0, keep = 0;
    void add(const Stats &s) {
        raw += s.raw; cap_pairs += s.cap_pairs; rim_angle += s.rim_angle;
        closed_tests += s.closed_tests; keep += s.keep;
    }
};
Stats total;
std::array<Stats, 14> by_rim{};
std::array<int, 14> hosts_by_rim{};
int num_hosts = 0, visited = 0;

bool admissible(const Graph &g, uint64_t used) {
    for (int f = 0; f < int(g.faces.size()); ++f)
        if (species[g.faces[f].word] == 0 && !g.collar(f)) return false;
    return g.lengths_possible() && az345_partial_gram::possible(g, used) && g.directions_possible();
}
std::vector<Mark> assignments(int n, const vector<Ring> &faces, const Ring &indices,
                              const vector<uint64_t> &masks, uint64_t rim, uint64_t &raw) {
    vector<Mark> kept;
    uint64_t used = 0;
    for (int f : indices) used |= masks[f];
    Graph g;
    Mark m;
    m.labels.resize(faces.size(), -1);
    auto walk = [&](auto &&self, size_t i) -> void {
        if (i < indices.size()) {
            int f = indices[i];
            for (int w = 0; w < int(words.size()); ++w) if (words[w].n == int(faces[f].size())) {
                m.labels[f] = w;
                g.push(faces[f], w, masks[f]);
                self(self, i + 1);
                g.pop();
            }
            return;
        }
        ++raw;
        for (int v = 0; v < n; ++v) if ((used >> v) & 1) {
            int extra = (rim >> v) & 1 ? max(1, 3 - g.degree[v]) : 0;
            if (g.degree[v] + extra > 5 || g.degree[v] + extra < 3 || g.sum[v] + 60*extra >= 360) return;
            m.sums[v] = g.sum[v];
        }
        if (admissible(g, used)) kept.push_back(m);
    };
    walk(walk, 0);
    return kept;
}
Ring key(const Graph &g) {
    Ring best;
    for (int i = 0; i < int(g.faces.size()); ++i)
        for (int j = 0; j < int(g.faces[i].v.size()); ++j)
            for (int sign : {-1, 1}) {
                Ring k = flag_code(g, i, j, sign);
                if (best.empty() || k < best) best = std::move(k);
            }
    return best;
}
}
extern "C" void az345_host(int n, int nf, const unsigned char *sizes, const unsigned char *cycles,
                           int, const unsigned char *, int) {
    using namespace fixed_cut;
    if (n < 4 || n > 13) throw logic_error("this benchmark uses 4 <= V <= 13");
    if (!visited++) { load_words(); load_collars(); }
    unsigned inside = 0;
    int r = az345_outer_shortcut::shortest(n, nf, sizes, cycles, &inside);
    static const int min_rim = getenv("AZ345_MIN_RIM") ? stoi(getenv("AZ345_MIN_RIM")) : 7;
    if (r < min_rim) return;
    ++hosts_by_rim[r];
    ++num_hosts;
    std::array<Ring, 2> ids;
    std::array<uint64_t, 2> vertices{}, raw{};
    std::array<int, 2> quads{};
    vector<Ring> fs(nf);
    vector<uint64_t> masks(nf);
    for (int f = 0; f < nf; ++f) {
        fs[f].assign(cycles, cycles+sizes[f]); cycles += sizes[f];
        for (int x : fs[f]) masks[f] |= uint64_t(1) << x;
        int side = (inside >> f) & 1;
        ids[side].push_back(f); vertices[side] |= masks[f];
        quads[side] += sizes[f] == 4;
    }
    uint64_t rim = vertices[0] & vertices[1];
    if (__builtin_popcountll(rim) != r) throw logic_error("cycle-side mismatch");
    auto left = assignments(n, fs, ids[0], masks, rim, raw[0]);
    auto right = assignments(n, fs, ids[1], masks, rim, raw[1]);
    Stats s;
    s.raw = raw[0]*raw[1]; s.cap_pairs = left.size()*right.size();
    std::set<Ring> unique;
    for (const auto &a : left) for (const auto &b : right) {
        bool ok = true;
        for (int v = 0; v < n; ++v) if (a.sums[v] + b.sums[v] >= 360) { ok = false; break; }
        if (!ok) continue;
        ++s.rim_angle;
        Graph g;
        for (int f = 0; f < nf; ++f) g.push(fs[f], max(a.labels[f], b.labels[f]), masks[f]);
        if (!admissible(g, vertices[0] | vertices[1])) continue;
        ++s.closed_tests;
        FaceData data(g);
        auto verdict = az345_metric::evaluate(data.vertices, data.angles);
        if (verdict != az345_metric::Verdict::advance && verdict != az345_metric::Verdict::deferred) continue;
        if (unique.insert(key(g)).second) {
            ++s.keep;
            if (getenv("AZ345_KEEP")) { cout << az345_metric::name(verdict) << ' '; print_faces(g); }
        }
    }
    if (min_rim >= 7 || getenv("AZ345_TRACE_HOST")) cerr << "host=" << visited << " qs=" << quads[0] << ',' << quads[1] << " raw=" << s.raw
         << " disks=" << left.size() << ',' << right.size() << " pairs=" << s.cap_pairs
         << " rim_angle=" << s.rim_angle << " closed_tests=" << s.closed_tests << " keep=" << s.keep << '\n';
    total.add(s);
    by_rim[r].add(s);
}
extern "C" void az345_summary(int, int, int) {
    using namespace fixed_cut;
    for (size_t r = 3; r < by_rim.size(); ++r) if (hosts_by_rim[r]) {
        const auto &s = by_rim[r];
        cerr << "rim=" << r << " hosts=" << hosts_by_rim[r] << " raw=" << s.raw
             << " cap_pairs=" << s.cap_pairs << " rim_angle=" << s.rim_angle
             << " closed_tests=" << s.closed_tests << " keep=" << s.keep << '\n';
    }
    cerr << "summary hosts=" << num_hosts << " raw=" << total.raw << " cap_pairs=" << total.cap_pairs
         << " rim_angle=" << total.rim_angle << " closed_tests=" << total.closed_tests
         << " keep=" << total.keep << '\n';
}
