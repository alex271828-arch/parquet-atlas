// Whole-word projection, partial Gram tests, and positive lengths on the
// same ordinary annulus counted by parquet_c5_h82_regular_branch.cpp.
#define H82_ORDINARY_LIBRARY
#include "parquet_c5_h82_regular_branch.cpp"
#define H82_JOINT_LIBRARY
#include "parquet_c5_h82_next_links_joint.cpp"
namespace ordinary {
int label(int a) { return a == 108 ? 5 : a / 30 + 1 + (a == 120); }
struct Search {
    Graph g;
    vector<int> rim;
    int n, next, fixed[8];
    vector<Matrix> transition;
    vector<unsigned char> passes, metric, unknown;
    uint64_t nodes = 0, leaves = 0;
    void walk(int pos, int first, int prev, int mask, int charge, bool equal_spokes) {
        if (pos == n) {
            if (charge + transition[0][prev][first] > 720)
                return;
            ++leaves;
            if (metric[mask])
                return;
            if (!g.lengths_possible())
                return;
            passes[mask] = 1;
            if (equal_spokes) {
                metric[mask] = 1;
                return;
            }
            az345_metric::Vec positive;
            FaceData data(g);
            int highest = 0;
            for (auto &face : g.faces)
                for (int a : face.v)
                    highest = max(highest, a);
            try {
                if (az345_metric::solve_lengths(data.vertices, data.angles, highest + 1, positive))
                    metric[mask] = 1;
            } catch (const az345_metric::Limit &) {
                unknown[mask] = 1;
            }
            return;
        }
        int a = rim[pos], b = rim[(pos + 1) % n], x = next + pos, y = next + (pos + 1) % n;
        for (int k = 0; k < 8; ++k) {
            int c = pos ? charge + transition[pos][prev][k] : charge;
            if (c > 720)
                continue;
            Ring cycle = {b, a, x};
            if (k == pent)
                cycle.push_back(next + n + pos);
            cycle.push_back(y);
            // Prefixes may have holes in the vertex IDs reserved for as-yet
            // absent pentagons. The native directions and metric checks accept
            // such names; all face cycles themselves use distinct vertices.
            uint64_t bits = 0;
            for (int v : cycle)
                bits |= uint64_t(1) << v;
            if (!g.intersects(cycle, bits))
                throw logic_error("invalid annulus");
            g.push(cycle, fixed[k], bits);
            ++nodes;
            bool allowed = true;
            for (int fi = 0; fi < (int)g.faces.size() && allowed; ++fi) {
                const auto &f = g.faces[fi];
                if ((bits & f.mask) && species[f.word] == 0)
                    allowed = g.collar(fi);
            }
            if (allowed && az345_partial_gram::possible(g, UINT64_MAX) && g.directions_possible())
                walk(pos + 1, pos ? first : k, k, mask | ((k == pent) << pos), c,
                     equal_spokes && (k < 5 || k == pent));
            g.pop();
        }
    }
    explicit Search(h82::Layer row) {
        h82::build(g, row);
        next = 0;
        array<int, 61> succ;
        succ.fill(-1);
        for (const auto &f : g.faces)
            for (size_t i = 0; i < f.v.size(); ++i) {
                int a = f.v[i], b = f.v[(i + 1) % f.v.size()];
                next = max(next, a + 1);
                if (!g.dir[b][a])
                    succ[a] = b;
            }
        int first = 0;
        while (succ[first] < 0)
            ++first;
        rim.push_back(first);
        while (succ[rim.back()] != first)
            rim.push_back(succ[rim.back()]);
        n = rim.size();
        transition.resize(n);
        for (int i = 0; i < n; ++i) {
            int v = rim[i], high = 0;
            for (auto &f : g.faces)
                for (size_t t = 0; t < f.v.size(); ++t)
                    if (f.v[t] == v)
                        high = max(high, angle(words[f.word].a[t]));
            for (int l = 0; l < 8; ++l)
                for (int k = 0; k < 8; ++k) {
                    int total = g.sum[v] + word[l][1] + word[k][0];
                    bool valid = g.degree[v] + 2 <= 5 && total < 360 &&
                                 2 * max({high, word[l][1], word[k][0]}) < total;
                    int a = word[l][2], b = word[k][3];
                    transition[i][l][k] =
                        valid ? 360 - total + free_defect(2, a + b, max(a, b)) + (k == pent ? 12 : 0) : bad;
                }
        }
        for (int k = 0; k < 8; ++k) {
            Ring w;
            for (int i : {1, 0, 3, 2})
                w.push_back(label(word[k][i]));
            if (k == pent)
                w.push_back(5);
            fixed[k] = h82::word_id(w);
        }
        passes.resize(1 << n);
        metric.resize(1 << n);
        unknown.resize(1 << n);
    }
};
} // namespace ordinary
#ifndef H82_PANEL_LIBRARY
int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    joint::load_tables(argv[1]);
    h82::Layer row;
    while (cin >> row[0] >> row[1] >> row[2] >> row[3] >> row[4]) {
        ordinary::Search s(row);
        s.walk(0, -1, -1, 0, 60, true);
        cout << s.nodes << ' ' << s.leaves;
        for (int k = 0; k < (1 << s.n); ++k)
            if (s.passes[k])
                cout << ' ' << k << ':' << (s.metric[k] ? 2 : 1) << ':' << int(s.unknown[k]);
        cout << endl;
    }
}
#endif
