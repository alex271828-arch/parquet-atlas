// Exact cyclic minimization for simple Q/P edge-panel collars, one spoke per rim vertex.
// Input from parquet_c5_h82_regular_branch.py. The two counts use all Q words,
// then those admitting a constructive metric with equal radial spokes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
namespace {
constexpr int bad = 3000, limit = 720, pent = 7;
// At positions i and i+1 on the old boundary, then on the new boundary
// at i+1 and i. The extra corner of a pentagonal panel has angle 108.
constexpr int word[8][4] = {{90, 90, 90, 90},   {60, 120, 60, 120}, {120, 60, 120, 60}, {60, 60, 120, 120},
                            {120, 120, 60, 60}, {60, 120, 120, 60}, {120, 60, 60, 120}, {108, 108, 108, 108}};
int free_defect(int deg, int sum, int largest) {
    if (sum >= 360 || deg > 5)
        return bad;
    int best = deg >= 3 && 2 * largest < sum ? 360 - sum : bad;
    if (deg < 5)
        for (int angle : {60, 90, 108, 120})
            best = min(best, free_defect(deg + 1, sum + angle, max(largest, angle)));
    return best;
}
using Matrix = array<array<int, 8>, 8>;
Matrix empty_matrix() {
    Matrix t;
    for (auto &row : t)
        row.fill(bad);
    return t;
}
struct Counter {
    int n = 0, q_limit = 0;
    vector<Matrix> transition;
    vector<vector<int>> sym;
    vector<unsigned char> reached;
    void walk(int pos, int mask, const Matrix &prefix) {
        if (pos == n) {
            for (int first = 0; first < 8; ++first)
                for (int last = 0; last < 8; ++last)
                    if (prefix[first][last] + transition[0][last][first] <= limit) {
                        reached[mask] = 1;
                        return;
                    }
            return;
        }
        for (int is_p = 0; is_p < 2; ++is_p) {
            Matrix next = empty_matrix();
            bool any = false;
            for (int first = 0; first < 8; ++first)
                for (int last = 0; last < 8; ++last) {
                    if (prefix[first][last] > limit)
                        continue;
                    for (int k = is_p ? pent : 0; k < (is_p ? pent + 1 : q_limit); ++k) {
                        const int cost = prefix[first][last] + transition[pos][last][k];
                        if (cost <= limit) {
                            next[first][k] = min(next[first][k], cost);
                            any = true;
                        }
                    }
                }
            if (any)
                walk(pos + 1, mask | (is_p << pos), next);
        }
    }
    pair<int, int> run(int how_many_q) {
        q_limit = how_many_q;
        reached.assign(1 << n, 0);
        for (int is_p = 0; is_p < 2; ++is_p) {
            auto start = empty_matrix();
            for (int k = is_p ? pent : 0; k < (is_p ? pent + 1 : q_limit); ++k)
                start[k][k] = 60;
            walk(1, is_p, start);
        }
        int total = 0, orbits = 0;
        for (int mask = 0; mask < (1 << n); ++mask)
            if (reached[mask]) {
                ++total;
                bool least = true;
                for (const auto &permutation : sym) {
                    int other = 0;
                    for (int i = 0; i < n; ++i)
                        if ((mask >> i) & 1)
                            other |= 1 << permutation[i];
                    if (!reached[other])
                        throw runtime_error("asymmetric test");
                    least &= mask <= other;
                }
                orbits += least;
            }
        return {total, orbits};
    }
};
} // namespace
#ifndef H82_ORDINARY_LIBRARY
int main() {
    int n, nsym;
    while (cin >> n >> nsym) {
        Counter count;
        count.n = n;
        count.transition.resize(n);
        count.sym.resize(nsym, vector<int>(n));
        for (auto &mat : count.transition) {
            int degree, sum, high;
            cin >> degree >> sum >> high;
            for (int from = 0; from < 8; ++from)
                for (int to = 0; to < 8; ++to) {
                    int total = sum + word[from][1] + word[to][0];
                    bool valid =
                        degree + 2 <= 5 && total < 360 && 2 * max({high, word[from][1], word[to][0]}) < total;
                    int a = word[from][2], b = word[to][3];
                    mat[from][to] =
                        valid ? 360 - total + free_defect(2, a + b, max(a, b)) + (to == pent ? 12 : 0) : bad;
                }
        }
        for (auto &perm : count.sym)
            for (int &k : perm)
                cin >> k;
        if (!cin)
            return 2;
        auto any = count.run(7), metric = count.run(5);
        if (metric.second > any.second)
            throw logic_error("metric does not strengthen predicate");
        cout << any.first << ' ' << any.second << ' ' << metric.first << ' ' << metric.second << '\n';
    }
}
#endif
