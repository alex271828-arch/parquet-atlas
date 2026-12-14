// Extend the simple one-spoke annulus to triangle edge panels. Consecutive T
// panels have a common outer tip. Four T panels plus the two end panels would
// give degree six, hence every T run has length <=3. The least non-T index
// is taken last in growth order, allowing every vertex to receive its final
// name on creation. The all-T cone would have valence >=10 at its apex.
#define H82_PANEL_LIBRARY
#include "parquet_c5_h82_regular_branch_gram.cpp"
#include <unordered_map>
#include "parquet_c5_h82_growth_p_support.hpp"
bool symbolic_gram = false;
struct Tqp : ordinary::Search {
    uint64_t budget;
    unordered_map<int, int> hit;
    vector<int> power;
    static constexpr int tri = 8;
    Tqp(h82::Layer r, uint64_t budget) : Search(r), budget(budget), power(n, 1) {
        for (int i = 1; i < n; ++i)
            power[i] = 3 * power[i - 1];
    }
    void walk(int anchor, int j, int head, int avail, int shape, int internal, bool equal_spokes) {
        if (nodes >= budget)
            return;
        if (j == n) {
            int charge = internal;
            for (int v = next; v < avail; ++v) {
                int high = 0;
                for (auto &f : g.faces)
                    for (size_t i = 0; i < f.v.size(); ++i)
                        if (f.v[i] == v)
                            high = max(high, angle(words[f.word].a[i]));
                int need = bad;
                for (int angle : {60, 90, 108, 120})
                    need = min(need, free_defect(g.degree[v] + 1, g.sum[v] + angle, max(high, angle)));
                charge += need;
            }
            if (charge > 720)
                return;
            ++leaves;
            auto it = hit.find(shape);
            if (it != hit.end() && it->second == 2)
                return;
            if (symbolic_gram) {
                int p = 0, q = 0;
                for (const auto &face : g.faces) {
                    p += face.v.size() == 5;
                    q += face.v.size() == 4;
                }
                // The basal pentagon contributes five sealed corners. Every
                // new pentagonal panel shares its two base corners with the
                // old rim; its other three corners are on the new boundary.
                int excess = internal - 12 * (5 + 2 * (p - 1));
                int pmax = (720 - excess) / 60;
                if (p > pmax || avail > 24 + 3 * pmax || int(g.faces.size()) + q > 44 + 4 * pmax)
                    return;
                FaceData data(g);
                auto verdict = az345_metric::partial_direction_gram(data.vertices, data.angles, avail);
                if (verdict == az345_metric::Verdict::deferred)
                    throw logic_error("symbolic Gram undecided");
                if (verdict != az345_metric::Verdict::advance)
                    return;
            }
            if (!g.lengths_possible())
                return;
            auto &status = hit[shape];
            status = max(status, 1);
            if (equal_spokes) {
                status = 2;
                return;
            }
            az345_metric::Vec ls;
            FaceData d(g);
            try {
                if (az345_metric::solve_lengths(d.vertices, d.angles, avail, ls))
                    status = 2;
            } catch (const az345_metric::Limit &) {
                status = 3;
            }
            return;
        }
        int i = (anchor + 1 + j) % n, a = rim[i], b = rim[(i + 1) % n];
        for (int k = 0; k <= tri && nodes < budget; ++k) {
            if ((i < anchor && k != tri) || (i == anchor && k == tri))
                continue;
            int hi = avail;
            int y = k == tri ? head : (j == n - 1 ? next : hi++);
            if (k != tri && y == head)
                continue;
            Ring cycle = {b, a, head};
            if (k == pent)
                cycle.push_back(hi++);
            if (k != tri)
                cycle.push_back(y);
            uint64_t mask = 0;
            for (int v : cycle)
                mask |= uint64_t(1) << v;
            if (!g.intersects(cycle, mask))
                continue;
            g.push(cycle, k == tri ? seed_word[4] : fixed[k], mask);
            ++nodes;
            bool ok = true;
            for (int v : cycle) {
                if (g.degree[v] > 5 || g.sum[v] >= 360) {
                    ok = false;
                    break;
                }
                if (v >= next && (g.degree[v] == 5 || g.sum[v] + 60 >= 360)) {
                    ok = false;
                    break;
                } // frontier tips still need an outside face
            }
            for (int f = 0; f < (int)g.faces.size() && ok; ++f)
                if ((mask & g.faces[f].mask) && species[g.faces[f].word] == 0)
                    ok = g.collar(f);
            if (ok && !h82_p_support::belts.empty()) {
                std::array<unsigned short, 100> typed;
                for (size_t f = 0; f < g.faces.size(); ++f)
                    typed[f] = 1 << g.faces[f].word;
                ok = h82_p_support::possible(g, typed);
            }
            int spent = internal + (j ? 360 - g.sum[a] : 0) + (j == n - 1 ? 360 - g.sum[b] : 0);
            if (ok && spent <= 720 && az345_partial_gram::possible(g, UINT64_MAX) && g.directions_possible())
                walk(anchor, j + 1, y, hi,
                     shape + power[i] * (k == tri    ? 0
                                         : k == pent ? 2
                                                     : 1),
                     spent, equal_spokes && (k < 5 || k == pent));
            g.pop();
        }
    }
};
int main(int argc, char **argv) {
    if (argc < 3 || argc > 5)
        return 2;
    joint::load_tables(argv[1]);
    symbolic_gram = argc == 5;
    if (argc >= 4)
        h82_p_support::init(argv[3]);
    h82::Layer row;
    uint64_t budget = stoull(argv[2]);
    while (cin >> row[0] >> row[1] >> row[2] >> row[3] >> row[4]) {
        Tqp s(row, budget);
        for (int k = 0; k <= 3; ++k)
            s.walk(k, 0, s.next, s.next + 1, 0, 60, true);
        cout << s.nodes << ' ' << s.leaves << ' ' << (s.nodes < budget);
        for (auto [code, status] : s.hit)
            cout << ' ' << code << ':' << status;
        cout << endl;
    }
}
