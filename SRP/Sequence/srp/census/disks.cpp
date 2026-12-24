// Enumerate oriented dual maps by dissecting their complementary disks.
#include <algorithm>
#include <array>
#include <cerrno>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <vector>
namespace canonical {

using namespace std;
using Cycle = vector<int>;
using Faces = vector<Cycle>;
inline Faces canon(Faces f) {
    int nv = 0, k = 120;
    for (const auto &c : f) {
        k = min(k, (int)c.size());
        for (int v : c)
            nv = max(nv, v + 1);
    }
    Faces sig(nv);
    for (const auto &c : f)
        for (int v : c)
            sig[v].push_back(c.size());
    for (auto &c : sig)
        sort(c.begin(), c.end());
    Faces best, bestSig;
    for (int hand = 0; hand < 2; hand++) {
        if (hand)
            for (auto &c : f)
                reverse(c.begin(), c.end());
        map<pair<int, int>, pair<int, int>> dart;
        for (int i = 0; i < (int)f.size(); i++)
            for (int j = 0; j < (int)f[i].size(); j++)
                dart[{f[i][j], f[i][(j + 1) % f[i].size()]}] = {i, j};
        for (int i = 0; i < (int)f.size(); i++)
            if ((int)f[i].size() == k)
                for (int j = 0; j < k; j++) {
                    Faces key;
                    for (int h = 0; h < k; h++)
                        key.push_back(sig[f[i][(j + h) % k]]);
                    if (!bestSig.empty() && bestSig < key)
                        continue;
                    if (bestSig != key) {
                        bestSig = key;
                        best.clear();
                    }
                    vector<pair<int, int>> queue = {{i, j}};
                    vector<char> used(f.size());
                    used[i] = 1;
                    Cycle labels(nv, -1);
                    int label = 0;
                    Faces ans;
                    for (size_t q = 0; q < queue.size(); q++) {
                        auto [a, b] = queue[q];
                        const auto &c = f[a];
                        Cycle row;
                        int n = c.size();
                        for (int h = 0; h < n; h++) {
                            int u = c[(b + h) % n], v = c[(b + h + 1) % n];
                            if (labels[u] < 0)
                                labels[u] = label++;
                            row.push_back(labels[u]);
                            auto other = dart.at({v, u});
                            if (!used[other.first]) {
                                used[other.first] = 1;
                                queue.push_back(other);
                            }
                        }
                        ans.push_back(row);
                    }
                    if (ans.size() != f.size())
                        throw runtime_error("disconnected dual");
                    if (best.empty() || ans < best)
                        best = std::move(ans);
                }
    }
    return best;
}
inline void write(ostream &out, const Faces &f) {
    out << "[";
    for (size_t i = 0; i < f.size(); ++i) {
        if (i)
            out << ",";
        out << "[";
        for (size_t j = 0; j < f[i].size(); ++j) {
            if (j)
                out << ",";
            out << f[i][j];
        }
        out << "]";
    }
    out << "]";
}
} // namespace canonical

using namespace std;
using Cycle = vector<int>;
const int INF = 100000000;
constexpr int MAX_FACE = 11;
int scale, sphereCurvature, minimumDefect;
vector<Cycle> words, roots, rotations;
vector<Cycle> compat;
map<Cycle, int> wordnum;
vector<int> deficit, share;
vector<vector<vector<int>>> cost;
map<Cycle, int> collarIndex;
vector<signed char> coveredCollars;
map<int, long> coverPrunes;
int currentRoot = -1;
int code(int a, int b) { return 256 * a + b; }
int rot(int i, int j) {
    const auto &r = rotations[i];
    return r[(j + (int)r.size()) % r.size()];
}

// Words on the same oriented boundary edge begin with the same two face
// sizes. Their local ranks follow the original word order (at most 33 in
// the current passes). A mask is always used in the context of one edge.
using Mask = uint64_t;
array<array<Cycle, MAX_FACE + 1>, MAX_FACE + 1> edgeWords;
vector<Mask> compatible;

struct Walks {
    // Several gaps at a vertex share the remaining corners. In that
    // case any positive length up to the bound is provisionally allowed.
    array<Mask, MAX_FACE + 1> exact{}, upto{};
    Mask get(int m, bool shared) const { return shared ? upto[m] : exact[m]; }
};
using BySize = array<Walks, MAX_FACE + 1>;
vector<BySize> outgoing, incoming;

void prepare_masks() {
    int n = words.size();
    vector<Mask> bit(n);
    for (int w = 0; w < n; ++w) {
        auto &list = edgeWords[words[w][0]][words[w][1]];
        if (list.size() >= 64)
            throw runtime_error("Too many words on an oriented edge for a 64-bit mask");
        bit[w] = Mask{1} << list.size();
        list.push_back(w);
    }
    compatible.resize(n);
    outgoing.resize(n);
    incoming.resize(n);
    for (int w = 0; w < n; ++w) {
        // A walk of length zero uses the same tile on both edges.
        // Rotating w back one position gives its incoming description.
        int y = rot(w, -1);
        incoming[w][words[y][0]].exact[0] = bit[y];
        for (int v = 0; v < n; ++v) {
            if (compat[w][v]) {
                if (words[w][0] != words[v][1] || words[w][1] != words[v][0])
                    throw runtime_error("Inconsistent edge compatibility");
                compatible[w] |= bit[v];
            }
            // cost[m-1][w][v] is finite exactly when the prescribed
            // endpoints admit the intervening walk. Store both projections,
            // w on the outgoing edge and rot(v,-1) on the incoming edge.
            if (words[w][0] != words[v][0])
                continue;
            int u = rot(v, -1);
            for (int m = 1; m <= MAX_FACE; ++m)
                if (cost[m - 1][w][v] < INF) {
                    outgoing[v][words[w][1]].exact[m] |= bit[w];
                    incoming[w][words[u][0]].exact[m] |= bit[u];
                }
        }
    }
    for (auto *table : {&outgoing, &incoming})
        for (auto &row : *table)
            for (auto &walk : row)
                for (int m = 1; m <= MAX_FACE; ++m)
                    walk.upto[m] = walk.upto[m - 1] | walk.exact[m];
}

void load() {
    ifstream f("domain.txt");
    int n;
    f >> scale >> n;
    sphereCurvature = 4 * scale;
    minimumDefect = INF;
    if (!f || n < 1)
        throw runtime_error("invalid domain table");
    words.resize(n);
    deficit.resize(n);
    share.resize(n);
    for (int i = 0; i < n; i++) {
        int d;
        if (!(f >> d) || d < 3 || d > 5)
            throw runtime_error("Invalid vertex word length");
        auto &w = words[i];
        w.resize(d);
        int k = 2 * scale;
        for (int &v : w) {
            f >> v;
            if (v < 3 || v > MAX_FACE || scale % v)
                throw runtime_error("invalid exact angle scale");
            k -= scale - 2 * scale / v;
        }
        if (k <= 0 || 60 % d)
            throw runtime_error("invalid tile defect");
        wordnum[w] = i;
        deficit[i] = k;
        share[i] = (60 / d) * k;
        minimumDefect = min(minimumDefect, k);
    }
    for (const auto &w : words) {
        Cycle x = w, rs;
        for (size_t j = 0; j < w.size(); j++) {
            rs.push_back(wordnum.at(x));
            rotate(x.begin(), x.begin() + 1, x.end());
        }
        rotations.push_back(rs);
    }
    compat.assign(n, Cycle(n));
    for (auto &r : compat)
        for (int &x : r)
            f >> x;
    int nr;
    f >> nr;
    roots.resize(nr);
    for (auto &r : roots) {
        int first;
        f >> first;
        int n = words.at(first).front();
        r.resize(n);
        r[0] = first;
        for (int j = 1; j < n; j++) {
            f >> r[j];
            if (words.at(r[j]).front() != n)
                throw runtime_error("mixed marked sizes");
        }
    }
    if (!f)
        throw runtime_error("incomplete domain");
    for (int i = 0; i < (int)roots.size(); i++)
        collarIndex[roots[i]] = i;
    vector<Cycle> successor(n);
    cost.assign(MAX_FACE + 1, vector<Cycle>(n, Cycle(n, INF)));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (compat[rot(i, -1)][j]) {
                cost[0][i][j] = 0;
                successor[i].push_back(j);
            }
    for (int m = 1; m <= MAX_FACE; m++)
        for (int i = 0; i < n; i++)
            for (int h : successor[i])
                for (int j = 0; j < n; j++)
                    cost[m][i][j] = min(cost[m][i][j], share[h] + cost[m - 1][h][j]);
    prepare_masks();
}
struct Tile {
    // Every admissible primal vertex has degree three, four or five.
    array<int, 5> v;
    int length;
    Tile(const Cycle &c) : length(c.size()) {
        if (length > 5)
            throw runtime_error("invalid tile length");
        copy(c.begin(), c.end(), v.begin());
    }
    int size() const { return length; }
    const int *begin() const { return v.data(); }
    const int *end() const { return begin() + length; }
    int operator[](int j) const { return v[j]; }
};
struct Patch {
    Cycle size, used;
    vector<Tile> tile;
    vector<Cycle> holes;
    Cycle knownGaps;
    struct Edges {
        int count = 0;
        array<int, MAX_FACE> head{}, word{};
    };
    vector<Edges> directed;
    int edge(int a, int b) const {
        if (a >= (int)directed.size())
            return -1;
        const auto &r = directed[a];
        for (int i = 0; i < r.count; i++)
            if (r.head[i] == b)
                return r.word[i];
        return -1;
    }
    int debt = 0;
    void add(const Cycle &t, int w) {
        tile.push_back(t);
        debt += deficit[w];
        directed.resize(size.size());
        for (size_t j = 0; j < t.size(); j++) {
            int a = t[j], b = t[(j + 1) % t.size()];
            used[a]++;
            auto &r = directed[a];
            if (r.count >= MAX_FACE)
                throw runtime_error("degree overflow");
            r.head[r.count] = b;
            r.word[r.count++] = rot(w, j);
        }
    }
};
Patch seed(const Cycle &r) {
    const int n = r.size();
    Patch p;
    p.size = {n};
    p.used = {0};
    for (int i : r)
        p.size.push_back(words[i][1]);
    p.used.resize(p.size.size());
    Cycle boundary;
    for (int j = 0; j < n; j++) {
        int w = r[j], a = 1 + j, b = 1 + (j + 1) % n;
        Cycle t = {0, a};
        boundary.push_back(a);
        for (size_t k = 2; k + 1 < words[w].size(); k++) {
            int v = p.size.size();
            p.size.push_back(words[w][k]);
            p.used.push_back(0);
            t.push_back(v);
            boundary.push_back(v);
        }
        t.push_back(b);
        p.add(t, w);
    }
    reverse(boundary.begin(), boundary.end());
    p.holes.push_back(boundary);
    return p;
}
// Each complementary disk has simple boundary. At v every disk incident to
// v needs a nonempty walk of corners between its two prescribed neighbours.
bool viable(const Patch &p, Cycle &gaps) {
    gaps.assign(p.size.size(), 0);
    struct Ends {
        array<int, MAX_FACE> first, last;
    };
    vector<Ends> arcs(p.size.size());
    if (p.debt > sphereCurvature)
        return false;
    for (const auto &h : p.holes)
        for (size_t j = 0; j < h.size(); j++) {
            int v = h[j], u = h[(j + h.size() - 1) % h.size()], w = h[(j + 1) % h.size()];
            int m = p.size[v] - p.used[v];
            if (m < 1)
                return false;
            int i = rot(p.edge(w, v), 1), f = p.edge(v, u);
            int k = gaps[v]++;
            if (k >= m)
                return false;
            arcs[v].first[k] = i;
            arcs[v].last[k] = f;
        }
    int lower = p.debt * 60;
    for (size_t v = 0; v < p.size.size(); v++) {
        int m = p.size[v] - p.used[v], ng = gaps[v];
        if (m < ng)
            return false;
        if (!ng) {
            if (m)
                return false;
            continue;
        }
        auto &r = arcs[v];
        if (ng == 1)
            lower += cost[m][r.first[0]][r.last[0]];
        else {
            array<int, MAX_FACE + 1> dp;
            dp.fill(INF);
            dp[0] = 0;
            for (int k = 0; k < ng; k++) {
                array<int, MAX_FACE + 1> next;
                next.fill(INF);
                for (int a = 0; a < m; a++)
                    if (dp[a] < INF)
                        for (int b = 1; a + b <= m; b++)
                            next[a + b] = min(next[a + b], dp[a] + cost[b][r.first[k]][r.last[k]]);
                dp = next;
            }
            lower += dp[m];
        }
        if (lower > sphereCurvature * 60)
            return false;
    }
    return lower <= sphereCurvature * 60;
}
bool proper(const Patch &p, const Cycle &t) {
    for (const auto &f : p.tile) {
        int n = 0, a = -1, b = -1;
        for (int u : t)
            if (find(f.begin(), f.end(), u) != f.end()) {
                a = b;
                b = u;
                if (++n > 2)
                    return false;
            }
        if (n == 2) {
            auto adjacent = [&](const auto &c) {
                int d = abs(int(find(c.begin(), c.end(), a) - find(c.begin(), c.end(), b)));
                return d == 1 || d + 1 == (int)c.size();
            };
            if (!adjacent(f) || !adjacent(t))
                return false;
        }
    }
    return true;
}
struct Choice {
    int hi, j;
    Cycle options;
};
// Recover the dihedral collar index at a completed dual vertex.
int closed_collar_id(const Patch &p, int v) {
    const int marked = roots[currentRoot].size();
    if (p.size[v] != marked || p.used[v] != marked)
        return -1;
    map<int, pair<int, int>> next;
    for (const auto &t : p.tile) {
        auto it = find(t.begin(), t.end(), v);
        if (it == t.end())
            continue;
        int k = it - t.begin(), d = t.size();
        Cycle w;
        for (int j = 0; j < d; j++)
            w.push_back(p.size[t[(k + j) % d]]);
        auto wi = wordnum.find(w);
        if (wi == wordnum.end())
            return -1;
        next[t[(k + 1) % d]] = {t[(k + d - 1) % d], wi->second};
    }
    if (int(next.size()) != marked)
        return -1;
    Cycle cycle;
    int first = next.begin()->first, u = first;
    do {
        auto it = next.find(u);
        if (it == next.end())
            return -1;
        cycle.push_back(it->second.second);
        u = it->second.first;
    } while (u != first && int(cycle.size()) < marked + 1);
    if (int(cycle.size()) != marked || u != first)
        return -1;
    Cycle reflected;
    for (auto it = cycle.rbegin(); it != cycle.rend(); it++) {
        Cycle w = words[*it];
        reverse(w.begin() + 1, w.end());
        reflected.push_back(wordnum.at(w));
    }
    Cycle best = cycle;
    for (Cycle x : {cycle, reflected})
        for (int j = 0; j < marked; j++) {
            best = min(best, x);
            rotate(x.begin(), x.begin() + 1, x.end());
        }
    auto found = collarIndex.find(best);
    return found == collarIndex.end() ? -1 : found->second;
}
// Only vertices of the last tile can have newly completed collars.
int earlier_collar(const Patch &p) {
    if (p.tile.empty())
        return -1;
    for (int v : p.tile.back()) {
        if (v == 0)
            continue;
        int id = closed_collar_id(p, v);
        if (id >= 0 && id < currentRoot) {
            // Only completed disk roots may cover this root. Freeze each
            // observed value until the end of this worker's search.
            auto &done = coveredCollars[id];
            if (done < 0)
                done = filesystem::exists("coverage/" + to_string(id) + ".done");
            if (done)
                return id;
        }
    }
    return -1;
}
void extend(const Patch &p, const Cycle &gaps, const Choice &c, int w, vector<Patch> &out) {
    Cycle h = p.holes[c.hi];
    rotate(h.begin(), h.begin() + c.j, h.end());
    int n = h.size();
    const auto &word = words[w];
    int d = word.size();
    Cycle t = {h[0], h[1]}, pos = {0, 1}, sizes = p.size;
    bool left = p.size[h[0]] - p.used[h[0]] == gaps[h[0]],
         right = p.size[h[1]] - p.used[h[1]] == gaps[h[1]];
    auto recurse = [&](auto &&self, int j, int last) -> void {
        if (j == d) {
            if (!proper(p, t))
                return;
            for (int i = 0; i < d; i++) {
                int a = t[i], b = t[(i + 1) % d];
                int rev = p.edge(b, a);
                if (p.edge(a, b) >= 0)
                    return;
                if (rev >= 0) {
                    if (pos[i] < 0 || pos[(i + 1) % d] != (pos[i] + 1) % n ||
                        !compat[rev][rot(w, i)])
                        return;
                }
            }
            Patch q = p;
            q.size = sizes;
            q.used.resize(sizes.size());
            q.add(t, w);
            q.holes.erase(q.holes.begin() + c.hi);
            for (int i = 0; i < d; i++)
                if (pos[i] >= 0) {
                    int k = (i + 1) % d;
                    while (pos[k] < 0)
                        k = (k + 1) % d;
                    Cycle gap = {t[i]};
                    for (int x = (pos[i] + 1) % n; x != pos[k]; x = (x + 1) % n)
                        gap.push_back(h[x]);
                    gap.push_back(t[k]);
                    for (int x = (k + d - 1) % d; x != i; x = (x + d - 1) % d)
                        gap.push_back(t[x]);
                    if (gap.size() > 2)
                        q.holes.push_back(gap);
                }
            if (viable(q, q.knownGaps))
                out.push_back(std::move(q));
            return;
        }
        bool fixed = (j == 2 && right) || (j == d - 1 && left);
        if (!fixed) {
            t.push_back(sizes.size());
            sizes.push_back(word[j]);
            pos.push_back(-1);
            self(self, j + 1, last);
            pos.pop_back();
            sizes.pop_back();
            t.pop_back();
        }
        for (int x = last + 1; x < n; x++) {
            if (j == 2 && right && x != 2)
                continue;
            if (j == d - 1 && left && x != n - 1)
                continue;
            if (sizes[h[x]] != word[j] || p.used[h[x]] >= p.size[h[x]])
                continue;
            t.push_back(h[x]);
            pos.push_back(x);
            self(self, j + 1, x);
            pos.pop_back();
            t.pop_back();
        }
    };
    recurse(recurse, 2, 1);
}
void output(const Patch &p, ostream &f) {
    // Primal vertices are the dual tiles. Follow their oriented cycles at each dual vertex.
    canonical::Faces faces(p.size.size());
    for (int v = 0; v < (int)p.size.size(); v++) {
        map<int, pair<int, int>> next;
        for (int i = 0; i < (int)p.tile.size(); i++) {
            auto &t = p.tile[i];
            auto it = find(t.begin(), t.end(), v);
            if (it == t.end())
                continue;
            int k = it - t.begin(), d = t.size();
            next[t[(k + 1) % d]] = {t[(k + d - 1) % d], i};
        }
        int first = next.begin()->first, u = first, n = 0;
        do {
            auto a = next.at(u);
            faces[v].push_back(a.second);
            u = a.first;
            if (++n > p.size[v])
                throw runtime_error("nonclosing primal face");
        } while (u != first);
        if (n != p.size[v])
            throw runtime_error("bad primal face");
    }
    canonical::write(f, canonical::canon(std::move(faces)));
    f << '\t' << currentRoot << '\n';
}
// A one-hole continuation sees only the cyclic boundary, the available
// corner counts, the old tile on each boundary edge, and forbidden chords.
// Memoized fillings retain every tile, including incidence with the boundary.
struct Filling {
    Cycle newSizes;
    vector<Cycle> tiles;
};
struct Capture {
    string key;
    Cycle boundary, index;
    int oldVertices, oldTiles;
    vector<Filling> answers;
    bool overflow = false;
};
unordered_map<string, vector<Filling>> memory;
vector<Capture *> active;
long hits = 0;
Capture signature(const Patch &p) {
    Capture c;
    c.oldVertices = p.size.size();
    c.oldTiles = p.tile.size();
    c.boundary = p.holes[0];
    int n = c.boundary.size();
    // Anchor at a minimal edge state; ties may miss hits but cannot add fillings.
    int anchor = 0;
    auto tag = [&](int i) {
        int u = c.boundary[i], v = c.boundary[(i + 1) % n];
        return make_pair(p.edge(v, u), p.size[u] - p.used[u]);
    };
    for (int j = 1; j < n; j++)
        if (tag(j) < tag(anchor))
            anchor = j;
    rotate(c.boundary.begin(), c.boundary.begin() + anchor, c.boundary.end());
    c.index.assign(c.oldVertices, -1);
    auto integer = [&](int x) {
        for (int k = 0; k < 4; k++)
            c.key.push_back(char((static_cast<unsigned>(x) >> (8 * k)) & 255));
    };
    integer(n);
    integer(p.debt);
    integer(c.oldVertices);
    for (int i = 0; i < n; i++) {
        int v = c.boundary[i];
        c.index[v] = i;
        auto t = tag(i);
        integer(t.first);
        integer(t.second);
    }
    vector<int> blocked;
    for (const auto &t : p.tile) {
        Cycle on;
        for (int v : t)
            if (c.index[v] >= 0)
                on.push_back(c.index[v]);
        if (n == 3 && on.size() == 3)
            blocked.push_back(65535);
        for (size_t i = 0; i < on.size(); i++)
            for (size_t j = 0; j < i; j++) {
                int a = min(on[i], on[j]), b = max(on[i], on[j]);
                if (b - a != 1 && b - a != n - 1)
                    blocked.push_back(code(a, b));
            }
    }
    sort(blocked.begin(), blocked.end());
    blocked.erase(unique(blocked.begin(), blocked.end()), blocked.end());
    for (int x : blocked)
        integer(x);
    return c;
}
void record(const Patch &p, ostream &out) {
    output(p, out);
    for (auto c : active) {
        if (c->overflow)
            continue;
        if (c->answers.size() >= 4) {
            c->overflow = true;
            c->answers.clear();
            continue;
        }
        Filling f;
        f.newSizes.assign(p.size.begin() + c->oldVertices, p.size.end());
        for (int i = c->oldTiles; i < (int)p.tile.size(); i++) {
            Cycle tile;
            for (int v : p.tile[i]) {
                int value =
                    v < c->oldVertices ? c->index[v] : (int)c->boundary.size() + v - c->oldVertices;
                if (value < 0)
                    throw runtime_error("outside vertex entered a complementary disk");
                tile.push_back(value);
            }
            f.tiles.push_back(std::move(tile));
        }
        c->answers.push_back(std::move(f));
    }
}
void restore(const Patch &p, const Capture &c, const Filling &f, ostream &out) {
    Patch q;
    q.tile = p.tile;
    q.size = p.size;
    q.size.insert(q.size.end(), f.newSizes.begin(), f.newSizes.end());
    for (const auto &t : f.tiles) {
        Cycle tile;
        for (int a : t)
            tile.push_back(a < (int)c.boundary.size() ? c.boundary[a]
                                                      : c.oldVertices + a - (int)c.boundary.size());
        q.tile.push_back(std::move(tile));
    }
    record(q, out);
}
volatile sig_atomic_t stopRequested = 0;
void requestStop(int) { stopRequested = 1; }
long nodes = 0, leaves = 0;
bool paused, sharing;
Cycle cursor, nextpath, upper;
long shareInterval = 0;
vector<Cycle> siblings;
// The next tile on a boundary edge must be the same at its two endpoints.
// Enforce arc consistency on these choices around each disk. At a vertex
// use the exact remaining length for a single gap, and a superset of lengths
// when the remaining corners must be distributed among several gaps.
bool ring_possible(const Patch &p, const Cycle &gaps, Choice *choice) {
    double best = 1.e50;
    Mask selected = 0;
    int hole = -1;
    for (const Cycle &h : p.holes) {
        ++hole;
        int n = h.size();
        struct Edge {
            int opposite, length;
            bool shared;
            Mask options;
        };
        vector<Edge> edges(n);
        for (int i = 0; i < n; ++i) {
            int a = h[i], b = h[(i + 1) % n];
            int opposite = p.edge(b, a);
            int length = p.size[a] - p.used[a] - gaps[a] + 1;
            edges[i] = {opposite, length, gaps[a] > 1, compatible[opposite]};
        }
        int areaUpper = 2 * scale - scale * n, chargeLower = 0;
        for (int i = 0; i < n; ++i) {
            int a = h[i], b = h[(i + 1) % n], prev = (i + n - 1) % n;
            auto &out = edges[i], &in = edges[prev];
            int last = in.opposite, start = rot(out.opposite, 1);
            out.options &= outgoing[last][p.size[b]].get(out.length, out.shared);
            in.options &= incoming[start][p.size[h[prev]]].get(out.length, out.shared);
            if (!out.options || !in.options)
                return false;
            if (p.holes.size() > 1) {
                areaUpper += (2 * scale / p.size[a]) * out.length;
                int k = INF;
                for (int m = out.shared ? 1 : out.length; m <= out.length; m++)
                    k = min(k, cost[m][start][last]);
                chargeLower += k;
            }
        }
        // In a disk each missing tile has its positive spherical excess.
        // The sum of those excesses is 360 minus the boundary angle losses.
        if (p.holes.size() > 1 && (areaUpper < minimumDefect || areaUpper * 60 < chargeLower))
            return false;
        bool changed = true;
        while (changed) {
            changed = false;
            for (int i = 0; i < n; i++) {
                int prev = (i + n - 1) % n;
                auto &out = edges[i], &in = edges[prev];
                const auto &list = edgeWords[p.size[h[i]]][p.size[h[(i + 1) % n]]];
                Mask keep = 0, supported = 0;
                for (Mask bits = out.options; bits; bits &= bits - 1) {
                    int w = list[__builtin_ctzll(bits)];
                    // Having chosen w leaves m-1 steps, including zero
                    // if both edges can be covered by that single tile.
                    const auto &walk = incoming[w][p.size[h[prev]]];
                    Mask partners = walk.get(out.length - 1, out.shared);
                    if (out.shared)
                        partners |= walk.exact[0];
                    if (partners & in.options) {
                        keep |= bits & -bits;
                        supported |= partners;
                    }
                }
                if (!keep)
                    return false;
                Mask valid = in.options & supported;
                changed |= keep != out.options || valid != in.options;
                out.options = keep;
                in.options = valid;
            }
        }
        if (choice)
            for (int i = 0; i < n; i++) {
                int a = h[i], b = h[(i + 1) % n];
                bool left = (edges[i].length == 1), right = (edges[(i + 1) % n].length == 1);
                const auto &list = edgeWords[p.size[a]][p.size[b]];
                double score = 0;
                for (Mask bits = edges[i].options; bits; bits &= bits - 1) {
                    int w = list[__builtin_ctzll(bits)];
                    auto &t = words[w];
                    int d = t.size();
                    if (left && t.back() != p.size[h[(i + n - 1) % n]])
                        continue;
                    if (right && t[2] != p.size[h[(i + 2) % n]])
                        continue;
                    if (left && right && ((n == 3) != (d == 3)))
                        continue;
                    double ways = 1;
                    for (int j = 2; j < d; j++) {
                        if ((j == 2 && right) || (j == d - 1 && left))
                            continue;
                        int matches = 0;
                        for (int k = 2; k < n; k++)
                            if (p.size[h[(i + k) % n]] == t[j])
                                matches++;
                        ways *= 1 + matches;
                    }
                    score += ways;
                }
                if (score < best) {
                    best = score;
                    choice->hi = hole;
                    choice->j = i;
                    selected = edges[i].options;
                    if (!score)
                        return false;
                }
            }
    }
    if (selected) {
        const auto &h = p.holes[choice->hi];
        int a = h[choice->j], b = h[(choice->j + 1) % h.size()];
        const auto &list = edgeWords[p.size[a]][p.size[b]];
        choice->options.clear();
        for (Mask bits = selected; bits; bits &= bits - 1)
            choice->options.push_back(list[__builtin_ctzll(bits)]);
    }
    return true;
}
string currentKey;
string bounds;
long previousNodes = 0;
// Child indices order the search lexicographically. "-" denotes the root
// as a lower endpoint and no limit as an upper endpoint.
Cycle endpoint(const string &s) {
    Cycle path;
    if (s == "-")
        return path;
    istringstream input(s);
    int i;
    while (input >> i) {
        if (i < 0)
            throw runtime_error("negative child index");
        path.push_back(i);
    }
    if (!input.eof() || path.empty())
        throw runtime_error("bad endpoint");
    return path;
}
bool ancestor(const Cycle &path, const Cycle &bound) {
    return path.size() < bound.size() && equal(path.begin(), path.end(), bound.begin());
}
// The cursor and the exact length of committed output constitute one receipt.
// A restart discards any uncommitted tail before rewalking this path.
void checkpoint(ostream &out, const Cycle &path, bool complete = false) {
    out.flush();
    const auto length = out.tellp();
    if (!out || length < 0)
        throw runtime_error("raw output failed");
    ofstream f(currentKey + ".tmp");
    f << previousNodes + nodes << " " << length;
    if (complete)
        f << bounds;
    for (int x : path)
        f << " " << x;
    f << "\n";
    f.close();
    if (!f)
        throw runtime_error("checkpoint write failed");
    filesystem::rename(currentKey + ".tmp", currentKey + (complete ? ".done" : ".cursor"));
}
void dfs(const Patch &p, Cycle &path, ostream &out) {
    if (!upper.empty() && path >= upper)
        return;
    const bool replay = !cursor.empty() && path < cursor;
    if (replay && !ancestor(path, cursor))
        return;
    if (!replay) {
        if (shareInterval && nodes && nodes % shareInterval == 0)
            sharing = filesystem::exists(currentKey + ".share");
        if (stopRequested || sharing) {
            nextpath = path;
            paused = true;
            return;
        }
        if (nodes && nodes % 100000 == 0)
            checkpoint(out, path);
        nodes++;
    }
    int covered = earlier_collar(p);
    if (covered >= 0) {
        coverPrunes[covered]++;
        // A coverage-pruned subtree is not a complete list of fillings of its
        // boundary. Never memoize such a subtree or any of its active ancestors.
        for (auto cap : active) {
            cap->overflow = true;
            cap->answers.clear();
        }
        return;
    }
    Cycle rootGaps;
    const auto &gaps = p.knownGaps.empty() ? rootGaps : p.knownGaps;
    if (gaps.empty() && !viable(p, rootGaps))
        return;
    Choice c;
    if (!ring_possible(p, gaps, &c))
        return;
    if (p.holes.empty()) {
        if (p.debt != sphereCurvature)
            throw runtime_error("bad curvature");
        record(p, out);
        leaves++;
        return;
    }
    // A subtree crossing either endpoint is only partially explored.
    bool memo = p.holes.size() == 1 && p.holes[0].size() <= 22 &&
                !replay && !ancestor(path, upper);
    Capture cap;
    if (memo) {
        cap = signature(p);
        auto found = memory.find(cap.key);
        if (found != memory.end()) {
            hits++;
            for (const auto &fill : found->second) {
                restore(p, cap, fill, out);
                leaves++;
            }
            return;
        }
        active.push_back(&cap);
    }
    int index = 0;
    for (int w : c.options) {
        vector<Patch> children;
        extend(p, gaps, c, w, children);
        for (auto &q : children) {
            path.push_back(index++);
            // On a request for work, unwind the stack, listing later
            // siblings of the cursor without visiting their descendants.
            if (!sharing)
                dfs(q, path, out);
            else if (upper.empty() || path < upper)
                siblings.push_back(path);
            path.pop_back();
            if (paused && !sharing) {
                if (memo)
                    active.pop_back();
                return;
            }
        }
    }
    if (memo) {
        active.pop_back();
        if (!paused && !cap.overflow) {
            if (memory.size() >= 400000)
                memory.clear();
            memory.emplace(std::move(cap.key), std::move(cap.answers));
        }
    }
}
// One byte per (root, part) in a stable file permits disjoint resumable workers.
struct RootLock {
    int fd;
    struct flock lock{};
    RootLock(int file, off_t root) : fd(file) {
        lock.l_type = F_WRLCK;
        lock.l_whence = SEEK_SET;
        lock.l_start = root;
        lock.l_len = 1;
        while (fcntl(fd, F_SETLKW, &lock) < 0)
            if (errno != EINTR)
                throw runtime_error("root lock failed");
    }
    ~RootLock() {
        lock.l_type = F_UNLCK;
        fcntl(fd, F_SETLK, &lock);
    }
};
int main(int argc, char **argv) {
    if (argc != 2 && argc != 3 && argc != 6) {
        cerr << "disks ROOT [SHARE_INTERVAL [PART LOWER UPPER]]\n";
        return 1;
    }
    signal(SIGTERM, requestStop);
    signal(SIGINT, requestStop);
    load();
    currentRoot = stoi(argv[1]);
    if (currentRoot < 0 || currentRoot >= int(roots.size()))
        throw runtime_error("bad root");
    int lockfile = open("roots.lock", O_RDWR | O_CREAT, 0644);
    if (lockfile < 0)
        throw runtime_error("cannot open roots.lock");
    if (argc >= 3)
        shareInterval = stol(argv[2]);
    const string id = to_string(currentRoot);
    const long part = argc == 6 ? stol(argv[3]) : -1;
    RootLock guard(lockfile, currentRoot + (part + 1) * roots.size());
    currentKey = "coverage/" + id;
    auto filename = "raw/" + id + ".jsonl";
    if (argc == 6) {
        if (part < 0)
            throw runtime_error("bad part");
        currentKey = "parts/" + id + "/" + to_string(part);
        filename = currentKey + ".jsonl";
        cursor = endpoint(argv[4]);
        upper = endpoint(argv[5]);
        bounds = string("\t") + argv[4] + "\t" + argv[5];
    }
    if (filesystem::exists(currentKey + ".done"))
        return 0;
    coveredCollars.assign(roots.size(), -1);
    uintmax_t committed = 0;
    if (filesystem::exists(currentKey + ".cursor")) {
        ifstream in(currentKey + ".cursor");
        if (!(in >> previousNodes >> committed))
            throw runtime_error("invalid cursor");
        Cycle saved;
        int x;
        while (in >> x) {
            if (x < 0)
                throw runtime_error("negative cursor index");
            saved.push_back(x);
        }
        if (!in.eof() || saved < cursor)
            throw runtime_error("invalid cursor path");
        cursor = std::move(saved);
    }
    if (!upper.empty() && cursor >= upper)
        throw runtime_error("cursor outside part");
    if (filesystem::exists(filename)) {
        if (filesystem::file_size(filename) < committed)
            throw runtime_error("truncated root journal");
        filesystem::resize_file(filename, committed);
    } else if (committed)
        throw runtime_error("missing root journal");
    ofstream out(filename, ios::app | ios::binary);
    if (!out)
        throw runtime_error("cannot append root journal");
    Patch p = seed(roots[currentRoot]);
    Cycle path;
    dfs(p, path, out);
    if (!coverPrunes.empty()) {
        ofstream proof(currentKey + ".cover-prunes", ios::app);
        for (auto [earlier, count] : coverPrunes)
            proof << previousNodes << " " << previousNodes + nodes << " " << earlier << " " << count
                  << "\n";
        proof.close();
        if (!proof)
            throw runtime_error("coverage-prune log failed");
    }
    checkpoint(out, nextpath, !paused);
    if (sharing) {
        ofstream offer(currentKey + ".offer");
        for (const auto &path : siblings) {
            for (int i : path)
                offer << i << " ";
            offer << "\n";
        }
        offer.close();
        if (!offer)
            throw runtime_error("cannot write split points");
        return 3;
    }
    if (!paused)
        filesystem::remove(currentKey + ".cursor");
}
