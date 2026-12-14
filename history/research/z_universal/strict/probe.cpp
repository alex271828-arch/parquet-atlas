// Grow several pentagon counts together starting from a single vertex.
// Reuse the collar and link propagation worker, with only two exact quotas.
// A breadth sample is a timing estimate, never a certificate.
#define Z_HOLE_BUDGET
#define WIDE_FOLDS
#define Z_BREADTH_SAMPLE
#define main serial_main
#include "../comparison/vertex_growth.cpp"
#undef main
#include <random>
#include <iomanip>

struct Entry {
    State state;
    int16_t first[max_vertices];
};
static vector<Entry> level, following;
static mt19937_64 rng;
static size_t width, seen;

static void sample_child(const State &s) {
    if (!s.live)
        return;
    if (!width) {
        State child = s;
        visit(child);
        return;
    }
    auto index = seen++;
    if (index >= width)
        index = uniform_int_distribution<size_t>(0, index)(rng);
    if (index >= width)
        return;
    auto &x = following[index];
    x.state = s;
    for (int i = 0; i < s.vertex_count; ++i)
        x.first[i] = word[first_d[i]];
}

static void trial(int w, uint64_t seed) {
    rng.seed(seed);
    seen = nodes = closed = fold_rejects = 0;
    State start;
    start.live = available[0];
    start.pay(w);
    add(start, w);
    if (!width) {
        visit(start);
        cout << seed << " " << nodes << " " << nodes << " 0 0 " << closed << endl;
        return;
    }
    sample_child(start);
    int depth = 0, partial = 0;
    long double weight = 1, predicted = 0;
    vector<size_t> first;
    while (seen) {
        if (!partial)
            first.push_back(seen);
        if (seen > width)
            ++partial;
        size_t count = min(seen, width);
        weight *= static_cast<long double>(seen) / count;
        predicted += count * weight;
        swap(level, following);
        seen = 0;
        for (size_t i = 0; i < count; ++i) {
            auto &x = level[i];
            State restored;
            for (int v = 0; v < x.state.vertex_count; ++v)
                add(restored, x.first[v]);
            visit(x.state);
        }
        if (++depth > max_darts)
            throw runtime_error("excess depth");
    }
    cout << seed << " " << nodes << " " << setprecision(14) << predicted << " " << depth << " "
         << partial << " " << closed;
    for (auto x : first)
        cout << " " << x;
    cout << endl;
}

int main(int argc, char **argv) {
    if (argc != 8)
        throw runtime_error("table root-index minimum-p width seed repeats dump");
    read_data(argv[1]);
    const int w = stoi(argv[2]), lo = stoi(argv[3]);
    width = stoull(argv[4]);
    if (w < 0 || w >= int(star.size()))
        throw runtime_error("bad probe");
    // A pentagon costs five 108-degree sectors. Other curvature is
    // measured in half-units of 60 degrees, just as in the old search.
    for (auto &q : price) {
        for (int j = 0; j < Ledgers::costs; ++j)
            if (j != 5 && j != 7)
                q.need[j] = 0;
    }
    ledger = Ledgers{};
    for (int i = 0; (available[0] >> i) & 1; ++i) {
        Quota q;
        q.need[5] = 5 * (lo + i);
        q.need[7] = 24 - 2 * (lo + i);
        ledger.insert(i, q);
    }
    fill(begin(ledger.triangles), end(ledger.triangles), available[0]);
    fill(begin(ledger.quads), end(ledger.quads), available[0]);
    root_family = 0;
    level.resize(width);
    following.resize(width);
    output.open(argv[7]);
    output.exceptions(ios::badbit | ios::failbit);
    for (int i = 0; i < stoi(argv[6]); ++i) {
        trial(w, stoull(argv[5]) + i);
        if (!i)
            output.close();
    }
}
