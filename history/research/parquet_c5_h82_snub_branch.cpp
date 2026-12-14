// Count an explicit subfamily of full H82 second layers with unresolved Q.
// Each counted incidence has a consistent regular face assignment with unit sides.
// Run research/parquet_c5_h82_snub_branch.py for the ledger-derived P domains
// and an independent check on the actual snub two-layer incidence map.
// c++ -O3 -std=c++17 -pthread research/parquet_c5_h82_snub_branch.cpp -o /tmp/h82-snub-branch
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"

namespace {
constexpr int N = 10;
int angles[7] = {0, 0, 0, 60, 90, 108, 120};
using Around = array<int, N>;
using Signature = array<int, 2 * N>;

int extra_cost(int degree, int sum, int largest) {
    if (sum >= 360 || degree > 5)
        return 1000;
    int best = (degree >= 3 && 2 * largest < sum) ? 360 - sum : 1000;
    if (degree < 5)
        for (int a : {60, 90, 108, 120})
            best = min(best, extra_cost(degree + 1, sum + a, max(largest, a)));
    return best;
}
int min_open[6][360][7];
void init_cost() {
    for (int d = 1; d <= 5; ++d)
        for (int s = 1; s < 360; ++s)
            for (int m = 3; m <= 6; ++m) {
                int best = 1000;
                for (int a : {60, 90, 108, 120})
                    best = min(best, extra_cost(d + 1, s + a, max(angles[m], a)));
                min_open[d][s][m] = best;
            }
}
struct Run {
    Graph seed;
    Around rim{}, panel{}, wedge{};
    int n0 = 0;
    array<uint64_t, 7> stages{};
    uint64_t snub = 0, no_wedge = 0, zero_wedge_mask = 0, global_dropped = 0;
    bool audit_budget = false;
    std::vector<std::string> no_wedge_words;
    vector<Ring> snub_faces;
    bool deep, optional, pent_domains, rhombi;
    Run(bool deep, bool optional, bool pent_domains, bool rhombi)
        : deep(deep), optional(optional), pent_domains(pent_domains), rhombi(rhombi) {
        h82::build(seed, {});
        array<int, 61> next;
        next.fill(-1);
        int start = -1;
        for (const auto &f : seed.faces)
            for (size_t i = 0; i < f.v.size(); ++i) {
                int a = f.v[i], b = f.v[(i + 1) % f.v.size()];
                n0 = max(n0, a + 1);
                if (!seed.dir[b][a]) {
                    next[b] = a;
                    if (seed.degree[b] == 2)
                        start = b;
                }
            }
        rim[0] = start;
        for (int i = 1; i < N; ++i)
            rim[i] = next[rim[i - 1]];
        if (next[rim[9]] != rim[0])
            throw logic_error("expected a rim of ten");
        for (int i = 0; i < N; ++i)
            if (seed.degree[rim[i]] != 2 + i % 2)
                throw logic_error("rim stations");
    }
    bool canonical() const {
        Signature s{};
        for (int i = 0; i < N; ++i) {
            s[2 * i] = wedge[i];
            s[2 * i + 1] = panel[i];
        }
        for (int off = 0; off < N; off += 2)
            for (int sign : {1, -1}) {
                Signature t{};
                for (int i = 0; i < N; ++i) {
                    int j = (off + sign * i + N) % N;
                    t[2 * i] = wedge[j];
                    t[2 * i + 1] = panel[(j + (sign == 1 ? 0 : 9)) % N];
                }
                if (t < s)
                    return false;
            }
        return true;
    }
    bool local(int i) const {
        int base_angle = rhombi && wedge[i] == 4 ? 60 : angles[wedge[i]];
        return seed.sum[rim[i]] + angles[panel[(i + 9) % N]] + angles[panel[i]] + base_angle < 360;
    }
    void enumerate(int i) {
        if (i == N) {
            if (local(0) && canonical())
                count();
            return;
        }
        for (int a : {3, 4, 5}) {
            panel[i] = a;
            if (i % 2) {
                wedge[i] = 0;
                if (local(i))
                    enumerate(i + 1);
            } else
                for (int w : {0, 3, 4, 5}) {
                    if (!w && !optional)
                        continue;
                    wedge[i] = w;
                    if (!i || local(i))
                        enumerate(i + 1);
                }
        }
    }
    void count() {
        int mask = 0;
        for (int i = 0; i < N; i += 2)
            if (wedge[i] == 4 && rhombi)
                mask |= 1 << i;
        int best = 0, subset = 0;
        do {
            bool ok = true;
            for (int i = 0; i < N; i += 2)
                if (seed.sum[rim[i]] + angles[panel[(i + 9) % N]] + angles[panel[i]] +
                        ((subset >> i) & 1 ? 60 : angles[wedge[i]]) >=
                    360)
                    ok = false;
            if (ok)
                check(subset, best);
            if (!audit_budget && best == (deep ? 7 : 6))
                break;
            subset = (subset - mask) & mask;
        } while (subset);
        for (int j = 0; j < best; ++j)
            ++stages[j];
        if (best == (deep ? 7 : 6) && all_of(wedge.begin(), wedge.end(), [](int w) { return w == 0; })) {
            ++no_wedge;
            string saved;
            for (int a : panel)
                saved += char('0' + a);
            no_wedge_words.push_back(saved);
            if (all_of(panel.begin(), panel.end(), [](int p) { return p >= 4; }))
                ++zero_wedge_mask;
        }
    }
    void check(int rhombus_mask, int &best) {
        best = max(1, best);
        Graph g = seed;
        array<int, 2 * N> parent, id;
        iota(parent.begin(), parent.end(), 0);
        id.fill(-1);
        auto root = [&](int a) {
            while (a != parent[a])
                a = parent[a];
            return a;
        };
        auto join = [&](int a, int b) { parent[root(a)] = root(b); };
        for (int i = 0; i < N; ++i) {
            if (panel[i] == 3)
                join(2 * i, 2 * i + 1);
            if (!wedge[i])
                join(2 * i, 2 * ((i + 9) % N) + 1);
        }
        int nv = n0;
        auto tip = [&](int a) {
            int r = root(a);
            if (id[r] < 0)
                id[r] = nv++;
            return id[r];
        };
        auto add_face = [&](Ring face, bool rhombus = false) {
            uint64_t mask = 0;
            for (int a : face)
                mask |= uint64_t(1) << a;
            if (size_t(__builtin_popcountll(mask)) != face.size() || !g.intersects(face, mask))
                return false;
            int word = face.size() == 3 ? seed_word[4] : face.size() == 4 ? seed_word[3] : seed_word[2];
            g.push(face, rhombus ? h82::wedge_word[1] : word, mask);
            return true;
        };
        for (int i = 0; i < N; ++i) {
            Ring p{rim[i], rim[(i + 1) % N], tip(2 * i + 1)};
            if (panel[i] == 5)
                p.push_back(nv++);
            if (panel[i] >= 4)
                p.push_back(tip(2 * i));
            if (!add_face(p))
                return;
            if (wedge[i]) {
                Ring f{rim[i], tip(2 * i)};
                for (int j = 0; j < wedge[i] - 3; ++j)
                    f.push_back(nv++);
                f.push_back(tip(2 * ((i + 9) % N) + 1));
                if (!add_face(f, (rhombus_mask >> i) & 1))
                    return;
            }
        }
        array<int, 61> next;
        next.fill(-1);
        int nb = 0, start = -1;
        array<int, 61> largest{};
        for (const auto &f : g.faces)
            for (size_t i = 0; i < f.v.size(); ++i) {
                int a = f.v[i], b = f.v[(i + 1) % f.v.size()];
                largest[a] = max(largest[a], words[f.word].a[i]);
                if (!g.dir[b][a]) {
                    if (a < n0 || b < n0 || next[a] >= 0)
                        return;
                    next[a] = b;
                    start = a;
                    ++nb;
                }
            }
        if (nb < 3)
            return;
        int ncycle = 0, x = start;
        do {
            ++ncycle;
            x = next[x];
        } while (x >= 0 && x != start && ncycle <= nb);
        if (x != start || ncycle != nb || nv != n0 + nb)
            return;
        best = max(best, 2);
        int defect = 0;
        for (int v = 0; v < nv; ++v) {
            if (v < n0)
                defect += 360 - g.sum[v];
            else {
                if (g.degree[v] > 5 || g.sum[v] >= 360)
                    return;
                defect += min_open[g.degree[v]][g.sum[v]][largest[v]];
            }
        }
        if (defect > 720)
            return;
        int p = 0, q = 0, excess = 0;
        for (int v = 0; v < n0; ++v)
            excess += 360 - g.sum[v];
        for (const auto &f : g.faces) {
            p += f.v.size() == 5;
            q += f.v.size() == 4;
            if (f.v.size() == 5)
                for (int v : f.v)
                    if (v < n0)
                        excess -= 12;
        }
        int pmax = (720 - excess) / 60;
        if (p > pmax || nv > 24 + 3 * pmax || int(g.faces.size()) + q > 44 + 4 * pmax) {
            ++global_dropped;
            return;
        }
        best = max(best, 3);
        if (!az345_partial_gram::possible(g, UINT64_MAX))
            return;
        best = max(best, 4);
        if (!g.directions_possible())
            return;
        best = max(best, 5);
        if (pent_domains)
            for (int i = 0; i < int(g.faces.size()); ++i)
                if (g.faces[i].v.size() == 5 && !g.collar(i))
                    return;
        best = max(best, 6);
        if (deep) {
            FaceData data(g);
            const auto verdict = az345_metric::partial_direction_gram(data.vertices, data.angles, nv);
            if (verdict == az345_metric::Verdict::deferred)
                throw logic_error("symbolic Gram deferred");
            if (verdict != az345_metric::Verdict::advance)
                return;
            best = max(best, 7);
        }
        bool all_tw = true;
        for (int i = 0; i < N; i++)
            all_tw &= (wedge[i] == (i % 2 ? 0 : 3));
        if (all_tw) {
            bool fwd = true, rev = true;
            for (int i = 0; i < N; ++i) {
                fwd &= panel[i] == (i % 2 ? 3 : 5);
                rev &= panel[i] == (i % 2 ? 5 : 3);
            }
            if (fwd || rev) {
                ++snub;
                for (const auto &f : g.faces)
                    snub_faces.push_back(f.v);
            }
        }
    }
};
} // namespace
int main(int argc, char **argv) {
    load_words();
    init_cost();
    h82::wedge_word = {h82::word_id({3, 3, 3}), h82::word_id({3, 6, 3, 6}), h82::word_id({3, 3, 6, 6}),
                       h82::word_id({3, 6, 6, 3})};
    h82::panel_z = h82::word_id({3, 3, 6, 6});
    bool deep = false, optional = false, domains = false, rhombi = false;
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--symbolic-gram")
            deep = true;
        else if (arg == "--wedge-rhombi")
            rhombi = true;
        else if (arg == "--optional-wedges")
            optional = true;
        else if (arg == "--pentagon-domains" && i + 1 < argc) {
            ifstream file(argv[++i]);
            if (!file)
                throw runtime_error("missing pentagon table");
            pdom.load(file, 5);
            domains = true;
        } else
            throw invalid_argument("unexpected option " + arg);
    }
    Run run(deep, optional, domains, rhombi);
    run.audit_budget = getenv("H82_AUDIT_GLOBAL") != nullptr;
    run.enumerate(0);
    for (uint64_t v : run.stages)
        cout << v << ' ';
    if(run.audit_budget)cerr << "global_dropped=" << run.global_dropped << "\n";
    cout<<"no_wedge_example="<<(run.no_wedge_words.size()==1?run.no_wedge_words[0]:"-")<<" ";
    cout << "no_wedge=" << run.no_wedge << " no_wedge_qp_only=" << run.zero_wedge_mask << " snub=" << run.snub
         << '\n';
    if (run.snub != 1)
        throw logic_error("snub lost");
    for (const auto &face : run.snub_faces) {
        for (int v : face)
            cout << v << ' ';
        cout << '\n';
    }
}
