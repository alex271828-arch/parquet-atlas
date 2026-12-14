// A dual experiment. Tiles are cyclic vertex stars. A partial face is a path
// in a precomputed trie of every allowed rotation of a marked facet collar.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr int max_darts = 300, max_words = 160, max_vertices = 60;
struct Mask {
    uint64_t b[3] = {};
    void set(int x) { b[x >> 6] |= uint64_t(1) << (x & 63); }
    Mask operator&(const Mask &t) const {
        return Mask{b[0] & t.b[0], b[1] & t.b[1], b[2] & t.b[2]};
    }
    bool has(int x) const { return (b[x >> 6] >> (x & 63)) & 1; }
    int pop() {
        for (int i = 0; i < 3; i++)
            if (b[i]) {
                int res = 64 * i + __builtin_ctzll(b[i]);
                b[i] &= b[i] - 1;
                return res;
            }
        return -1;
    }
};
// Change only the mask width when using finer subdivisions. No floating
// arithmetic enters the C++ search.
#ifdef WIDE_FOLDS
using Cells = unsigned __int128;
istream &operator>>(istream &in, Cells &value) {
    string token;
    if (!(in >> token))
        return in;
    value = 0;
    for (char c : token) {
        if (c < '0' || c > '9' || value > (~Cells(0) - (c - '0')) / 10)
            throw runtime_error("invalid fold mask");
        value = 10 * value + (c - '0');
    }
    return in;
}
#else
using Cells = uint64_t;
#endif
struct Prefix {
    int extend[max_words] = {};
    Mask after, before;
    int family = -1, kind = -1;
    int parent = 0, last = 0, length = 0;
    // The trie already indexes appends. Index valid prepends as well.
    int prepend_index = -1;
    Cells closed_folds[5] = {}, open_folds[5] = {};
    int max_extension_family = -1;
    Cells incoming = 0;
    uint64_t possible = 0, longer = 0, terminal = 0;
};
vector<Prefix> trie(1);
vector<array<int, max_words>> prepends;
int prepend_word(int q, int b) {
    if (!q)
        return trie[0].extend[b];
    int start = prepend_word(trie[q].parent, b);
    if (!start)
        throw runtime_error("missing rotation");
    return trie[start].extend[trie[q].last];
}
struct Star {
    int left, right, valence;
};
vector<Star> star;
struct Quota {
    int need[11] = {}; // d3,d4,d5,60,90,108,120,h and additional inequalities
    void extend() {
        // Every additional vertex contributes nonnegative amounts to
        // these three linear forms. Check the local costs when loading.
        int a = need[0], b = need[1], c = need[2], r = need[4], p = need[5], u = need[6],
            h = need[7];
        need[8] = 2 * a + b - u;
        need[9] = 3 * a + 3 * b + c - r - p - u;
        need[10] = h + p - a - b - c;
    }
};
#include "vertex_domains.hpp"
vector<Quota> price;
#ifdef Z_HOLE_BUDGET
// Both Python table writers number the cyclic words lexicographically over
// 3456. The first letters of the d rotations, sorted with repetitions, are
// exactly the d letters of this star in sorted order. Recover them without
// changing the saved table format and check every face while loading it.
int sector[max_words];
void recover_sectors() {
    constexpr int degrees[] = {60,90,108,120};
    for (int i=0; i<int(star.size()); ++i) {
        int rank=0, w=i;
        for (int j=0; j<star[i].valence; ++j) {
            rank += (w<i);
            w = star[w].left;
        }
        if (w!=i) throw runtime_error("invalid star rotation");
        int k=0;
        while (k<4 && rank>=price[i].need[k+3])
            rank -= price[i].need[3+k++];
        if (k==4) throw runtime_error("invalid sector multiplicity");
        sector[i]=degrees[k];
    }
}
void verify_sectors(const vector<int> &w, bool z) {
    int n=int(w.size()), total=0;
    for (int i:w) {
        int x=sector[i];
        if ((n==3 && x!=60) || (n==5 && x!=108) ||
            (n==4 && (x==108 || (x==90)!=(sector[w[0]]==90))))
            throw runtime_error("inconsistent sector in collar table");
        total+=x;
    }
    if (total!=180*(n-2) || z!=(n==4 && sector[w[0]]!=sector[w[2]]))
        throw runtime_error("inconsistent face in collar table");
}
#endif
vector<vector<int>> root;
vector<Jobs> available, required;
int root_family, grid = 0;
bool batched = false;
// A set bit in lower means every earlier family available in that job
// was a root alternative. At this root, none of those can be used.
Jobs cut, lower;
uint64_t nodes, weighted, closed, limit, fold_rejects, visits[max_jobs];
ofstream output;

void read_data(string table) {
    ifstream in(table);
    int nw, nt;
    in >> nw >> nt;
    if (!in || nw <= 0 || nw > max_words || nt < 1)
        throw runtime_error("word count");
    star.resize(nw);
    // Negative header introduces the batched format. Single-inventory
    // tables from vertex_growth.py remain readable.
    int header;
    if (!(in >> header) || header < -max_jobs)
        throw runtime_error("missing inventory");
    batched = header < 0;
    int nj = batched ? -header : 1;
    if (batched)
        in >> grid;
    for (int id = 0; id < nj; ++id) {
        Quota q;
        q.need[0] = header;
        for (int j = batched ? 0 : 1; j < 8; ++j) {
            if (!(in >> q.need[j]) || q.need[j] < 0)
                throw runtime_error("invalid quota");
        }
        int v = q.need[0] + q.need[1] + q.need[2];
        if (v < 4 || v > max_vertices)
            throw runtime_error("vertex count");
        q.extend();
        ledger.insert(id, q);
    }
    price.resize(nw);
    for (int i = 0; i < nw; i++) {
        auto &s = star[i];
        in >> s.left >> s.right >> s.valence;

        auto &q = price[i];
        for (int j = 0; j < 8; j++)
            in >> q.need[j];
        q.extend();
        for (int x : q.need)
            if (x < 0)
                throw runtime_error("bad inequality");
        if (s.left < 0 || s.left >= nw || s.right < 0 || s.right >= nw || s.valence < 3 ||
            s.valence > 5)
            throw runtime_error("invalid sector transitions");
    }
#ifdef Z_HOLE_BUDGET
    recover_sectors();
#endif
    for (int i = 0; i < nt; i++) {
        int f, z, k;
        in >> f >> z >> k;
        if (!in || k < 3 || k > 5)
            throw runtime_error("invalid face size");
        vector<int> w(k);
        Cells cells[5] = {};
        for (int j = 0; j < k; j++)
            in >> w[j] >> cells[j];
        for (int x : w)
            if (x < 0 || x >= nw)
                throw runtime_error("invalid corner index");
#ifdef Z_HOLE_BUDGET
        verify_sectors(w, z);
#endif
        if (!in || f < 0 || f > int(root.size()))
            throw runtime_error("incorrect collar table");
        Jobs present = 1, seed = 1;
        if (batched && (!(in >> present >> seed) || !present || (seed & ~present) ||
                        (nj < 64 && (present >> nj))))
            throw runtime_error("invalid inventory mask");
        if (f == int(root.size())) {
            root.push_back(w);
            available.push_back(present);
            required.push_back(seed);
        } else if (present != available[f] || seed != required[f])
            throw runtime_error("inconsistent family");
        int q = 0;
        for (int n = 1; n <= k; n++) {
            int key = w[n - 1];
            if (!trie[q].extend[key]) {
                trie[q].extend[key] = trie.size();
                trie.emplace_back();
                trie.back().parent = q;
                trie.back().last = key;
                trie.back().length = n;
            }
            q = trie[q].extend[key];
            auto &a = trie[q];
            a.possible |= present;
            a.incoming |= cells[k - 1];
            for (int j = 0; j < n; j++)
                a.open_folds[j] |= cells[j];
            if (n < k) {
                // a new vertex has its edge to us at sector b.
                // The next sector after b in the vertex belongs to this face.
                a.max_extension_family = max(a.max_extension_family, f);
                a.longer |= present;
                a.after.set(star[w[n]].right);
                a.before.set(w[k - 1]);
            } else {
                if (a.family != -1 && a.family != f)
                    throw runtime_error("ambiguous ring");
                // Equivalent directed presentations can have different interval
                // enclosures. Keep the union at each edge.
                for (int j = 0; j < k; j++)
                    a.closed_folds[j] |= cells[j];
                a.family = f;
                a.terminal |= present;
                // 90 degree corner totals already distinguish R from A.
                a.kind = z ? 6 : k;
            }
        }
    }
    if (batched)
        for (int q = 1; q < int(trie.size()); ++q) {
            auto &p = trie[q];
            if (!p.longer)
                continue;
            p.prepend_index = prepends.size();
            auto &table = prepends.emplace_back();
            auto prev = p.before;
            for (int w = prev.pop(); w >= 0; w = prev.pop()) {
                table[w] = prepend_word(q, w);
                if (!table[w])
                    throw runtime_error("missing predecessor");
            }
        }
    if (grid)
        for (int w = 0; w < nw; ++w)
            charts.read(in, w, star[w].valence);
    if (!in)
        throw runtime_error("bad input");
}
struct State {
    // A child inherits all compatible jobs until a necessary test eliminates them.
    int vertex_count = 0, dart_count = 0;
    int16_t twin[max_darts] = {};
    Jobs live = 0;
    Quota used;
    Jobs allows(int w) const { return ledger.allows(live, used, price[w]); }
    void pay(int w) {
        live = allows(w);
        for (int i = 0; i < Ledgers::costs; ++i)
            used.need[i] += price[w].need[i];
    }
};
// A dart labels an outgoing half-edge at a vertex. word[d] is the
// complete star rotated to the sector immediately preceding this dart.
// Its face successor is next_d[twin[d]]. The vertex arrays only grow at
// the tail, so returning from a child discards its additions via dart_count.
int16_t first_d[max_vertices], word[max_darts], prev_d[max_darts], next_d[max_darts],
    owner[max_darts];
int add(State &s, int w) {
    int start = s.dart_count, d = star[w].valence;
    if (start + d > max_darts || s.vertex_count >= max_vertices)
        throw runtime_error("star exceeds vertex budget");
    first_d[s.vertex_count] = start;
    for (int i = 0; i < d; i++) {
        int a = s.dart_count++;
        word[a] = w;
        prev_d[a] = start + (i + d - 1) % d;
        next_d[a] = start + (i + 1) % d;
        owner[a] = s.vertex_count;
        s.twin[a] = -1;
        w = star[w].left;
    }
    ++s.vertex_count;
    return start;
}
void link(State &s, int a, int b) {
    s.twin[a] = b;
    s.twin[b] = a;
}
struct Work {
#ifdef Z_HOLE_BUDGET
    int16_t hole[max_darts];
    bool fresh[max_darts];
#endif
    int end_path[max_darts], start_path[max_darts], unpaired[max_darts], count = 0, faces = 0;
    int path_id[max_darts], head[max_darts];
    Cells cell[max_darts];
    uint64_t neighbors[max_vertices] = {};
    int triangles = 0, trapezoids = 0, quadrangles = 0;
    int edges[5];
};
#ifdef Z_HOLE_BUDGET
// The connected embedded graph starts with a facial cycle. Each open
// complementary disk has k free stubs, separated by known face paths.
// If the filling adds v vertices, e edges and f faces (including those
// continued from those paths), then v-e+f=1. Its new vertices have 2e-k
// corners. Subtracting their angles from 360v gives their total defect
// K = 360+180k-sum(180-alpha), summed over the known path corners.
// This holds with multiplicity even at a cut vertex of the growing graph.
bool hole_budget(const State &s, Work &a) {
    for (int i=0; i<a.count; ++i) a.hole[a.unpaired[i]]=-1;
    int holes=0;
    for (int i=0; i<a.count; ++i) {
        int start=a.unpaired[i];
        if (a.hole[start]>=0) continue;
        uint64_t owners=0;
        int k=0, K=360, d=start;
        do {
            a.hole[d]=holes;
            owners |= uint64_t(1)<<owner[d];
            ++k;
            K+=180;
            d=next_d[d];
            for (;;) {
                K-=180-sector[word[d]];
                if (s.twin[d]<0) break;
                d=next_d[s.twin[d]];
            }
        } while (d!=start);
        // Positive defects in this alphabet are 12j+30h, j,h>=0.
        if (K<0 || K%6 || K==6 || K==18) return false;
        if (K==0) {
            if (k%2) return false; // only existing stubs can be paired
        } else if (s.vertex_count>=3 && __builtin_popcountll(owners)<3) {
            // Some new vertex lies in this hole. Removing all its ports
            // would separate that vertex from at least one old root vertex.
            return false;
        }
        a.fresh[holes++]=(K>0);
    }
    // Thickening the known graph gives an orientable surface. Its boundary
    // circles are exactly the closed faces and the holes just traversed.
    return s.vertex_count-(s.dart_count-a.count)/2+(a.faces-a.count)+holes==2;
}
#endif
// The least eligible root convention is per job. Lower-numbered families
// are allowed when they were not in this job's mandatory root menu.
Jobs terminal(const Prefix &p) {
    return p.family < 0 ? 0
                        : (p.family < root_family ? p.terminal & ~required[p.family] : p.terminal);
}
// Intersect each edge's two domains and propagate surviving joint boxes
// until no endpoint can narrow its partner. Finite masks only lose bits.
bool propagate(const State &s, Work &a) {
    uint64_t dirty = (uint64_t(1) << s.vertex_count) - 1;
    for (int d = 0; d < s.dart_count; ++d) {
        int b = s.twin[d];
        if (b >= 0)
            a.cell[d] &= a.cell[b];
        if (!a.cell[d])
            return false;
    }
    while (dirty) {
        int v = __builtin_ctzll(dirty);
        dirty &= dirty - 1;
        int d = first_d[v], w = word[d], n = star[w].valence;
        const auto &out = charts.project(w, n, a.cell + d);
        if (!out[0])
            return false;
        for (int i = 0; i < n; ++i) {
            if (a.cell[d + i] == out[i])
                continue;
            a.cell[d + i] = out[i];
            int b = s.twin[d + i];
            if (b >= 0) {
                a.cell[b] = out[i];
                dirty |= uint64_t(1) << owner[b];
            }
        }
    }
    return true;
}
// Read every maximal path, starting at a free incoming half-edge,
// then every remaining cycle. A path with no longer allowed word
// must close to itself. Repeat after such a forced pairing.
bool scan(State &s, Work &a) {
    while (true) {
        int forced = -1, other = -1;
        a.count = a.faces = a.triangles = a.trapezoids = a.quadrangles = 0;
        fill_n(a.path_id, s.dart_count, -1);
        fill_n(a.cell, s.dart_count, ~Cells(0));
        fill_n(a.neighbors, s.vertex_count, 0);
        for (int d = 0; d < s.dart_count; d++) {
            int b = s.twin[d];
            if (b < 0) {
                a.unpaired[a.count++] = d;
                continue;
            }
            uint64_t bit = uint64_t(1) << owner[b];
            auto &seen = a.neighbors[owner[d]];
            if ((seen & bit) || owner[d] == owner[b])
                return false;
            seen |= bit;
        }
        for (int pass = 0; pass < 2; pass++)
            for (int first = 0; first < s.dart_count; first++) {
                if (a.path_id[first] >= 0 || (!pass && s.twin[prev_d[first]] >= 0))
                    continue;
                int d = first, q = 0;
                uint64_t used = 0;
                a.head[a.faces] = first;
                int n = 0;
                for (;;) {
                    uint64_t bit = uint64_t(1) << owner[d];
                    if (used & bit)
                        return false;
                    used |= bit;
                    a.path_id[d] = a.faces;
                    q = trie[q].extend[word[d]];
                    if (!q)
                        return false;
                    a.edges[n++] = d;
                    int b = s.twin[d];
                    if (b < 0) {
                        a.end_path[d] = q;
                        a.start_path[prev_d[first]] = q;
                        auto &r = trie[q];
                        // If every possible extension has lower index, a job
                        // for which all such families are roots must close here.
                        Jobs longer =
                            r.max_extension_family < root_family ? r.longer & ~lower : r.longer;
                        s.live &= longer | terminal(r);
                        if (!s.live)
                            return false;
                        if (!(s.live & longer)) {
                            if (s.twin[prev_d[first]] >= 0)
                                return false;
                            forced = d;
                            other = prev_d[first];
                        }
                        break;
                    }
                    d = next_d[b];
                    if (d == first) {
                        auto &r = trie[q];
                        s.live &= terminal(r);
                        if (r.kind == 3)
                            s.live &= ledger.triangles[++a.triangles];
                        if (r.kind == 6)
                            ++a.trapezoids;
                        if (r.kind == 4 || r.kind == 6)
                            s.live &= ledger.quads[++a.quadrangles];
                        if (!s.live)
                            return false;
                        break;
                    }
                }
                auto &r = trie[q];
                bool is_open = s.twin[a.edges[n - 1]] < 0;
                const auto *folds = is_open ? r.open_folds : r.closed_folds;
                if (grid && is_open) {
                    a.cell[prev_d[first]] &= r.incoming;
                    a.cell[a.edges[n - 1]] &= folds[n - 1];
                }
                for (int k = 0; k < n - int(is_open); k++) {
                    int x = a.edges[k], y = s.twin[x];
                    if (!(a.cell[y] & folds[k]))
                        return false;
                    a.cell[x] = folds[k];
                }
                a.faces++;
            }
        if (forced < 0)
            break;
        link(s, forced, other);
    }
    // The sectors on either side of an edge belong to different facets.
    for (int d = 0; d < s.dart_count; d++) {
        if (a.path_id[d] == a.path_id[next_d[d]])
            return false;
    }
    return true;
}
bool pairable(const Work &a, int x, int y) {
#ifdef Z_HOLE_BUDGET
    if (a.hole[x]!=a.hole[y]) return false;
#endif
    if (owner[x] == owner[y] || (a.neighbors[owner[x]] & (uint64_t(1) << owner[y])))
        return false;
    auto &ending = trie[a.end_path[x]];
    if (a.path_id[x] == a.path_id[next_d[y]]) {
        if (!terminal(ending))
            return false;
    } else if (!ending.after.has(word[y]) || !trie[a.start_path[y]].before.has(word[x]))
        return false;
    if (a.path_id[y] == a.path_id[next_d[x]]) {
        if (!terminal(trie[a.end_path[y]]))
            return false;
    } else if (!trie[a.end_path[y]].after.has(word[x]) ||
               !trie[a.start_path[x]].before.has(word[y]))
        return false;
    return true;
}
// Paying for a new star is only useful if the two incident faces can
// extend simultaneously.  The new crease and both adjacent rays at its
// old endpoint already have masks. Test their support before branching.
Jobs extension(const Work &a, int d, int w) {
    const auto &end = trie[a.end_path[d]], &start = trie[a.start_path[d]];
    const auto &left = trie[end.extend[star[w].left]];
    const auto &right = trie[prepends[start.prepend_index][w]];
    Jobs jobs = left.possible & right.possible;
    if (!jobs || !grid)
        return jobs;
    auto cell = left.open_folds[end.length - 1] & right.open_folds[0] & a.cell[d];
    auto prev = end.length == 1 ? left.incoming : left.open_folds[end.length - 2];
    if (!cell || !(a.cell[prev_d[d]] & prev) || !(a.cell[next_d[d]] & right.open_folds[1]))
        return 0;
    return jobs;
}
#ifdef VERTEX_SPLIT
static bool donate_child(const State &child);
#endif
#ifdef Z_BREADTH_SAMPLE
static void sample_child(const State &child);
#endif
void visit(State &s) {
#ifdef VERTEX_TIME_LIMIT
    if (!(nodes & 511) && search_deadline_reached()) {
        cut = required[root_family]; // Conservatively keep the entire interrupted root open.
        return;
    }
#endif
    s.live &= ~cut;
    if (limit) {
        // The experimental cap is charged to each job separately.
        // Never infer a negative result for a truncated job.
        for (Jobs bits = s.live; bits; bits &= bits - 1) {
            int j = __builtin_ctzll(bits);
            if (visits[j] >= limit)
                cut |= Jobs(1) << j;
            else
                ++visits[j];
        }
        s.live &= ~cut;
    }
    if (!s.live)
        return;
    if (nodes == numeric_limits<uint64_t>::max())
        throw overflow_error("search count");
    ++nodes;
    weighted += __builtin_popcountll(s.live);
#ifdef TRACK_INVENTORIES
    if (record_inventory_visit(s.live, s.vertex_count))
        return;
#endif
    Work a;
    if (!scan(s, a))
        return;
#ifdef Z_HOLE_BUDGET
    if (a.count && !hole_budget(s,a))
        return;
#endif
    if (grid && !propagate(s, a)) {
        ++fold_rejects;
        return;
    }
    if (!a.count) {
        s.live = ledger.exact(s.live, s.used);
        if (!s.live || a.trapezoids < 2 || s.vertex_count - s.dart_count / 2 + a.faces != 2)
            return;
        // Any two convex facets sharing two vertices must share their connecting edge.
        uint64_t seen[max_vertices] = {};
        for (int i = 0; i < a.faces; i++) {
            int d = a.head[i], first = d;
            uint64_t vertices = 0;
            do {
                vertices |= uint64_t(1) << owner[d];
                d = next_d[s.twin[d]];
            } while (d != first);
            do {
                int v = owner[d], f = next_d[s.twin[d]];
                uint64_t other = vertices ^ (uint64_t(1) << v);
                if ((seen[v] & other) & ~a.neighbors[v])
                    return;
                if ((a.neighbors[v] & other) !=
                    ((uint64_t(1) << owner[f]) | (uint64_t(1) << owner[s.twin[prev_d[d]]])))
                    return;
                seen[v] |= other;
                d = f;
            } while (d != first);
        }
        // Grouped and split requests can overlap. Emit a record per job.
        for (Jobs bits = s.live; bits; bits &= bits - 1) {
            ++closed;
            if (!output.is_open())
                continue;
            if (batched)
                output << __builtin_ctzll(bits) << ' ';
            for (int i = 0; i < a.faces; i++) {
                if (i)
                    output << ' ';
                int d = a.head[i], first = d;
                do {
                    if (d != first)
                        output << ',';
                    output << owner[d] << '/' << word[d];
                    d = next_d[s.twin[d]];
                } while (d != first);
            }
            output << '\n';
        }
        return;
    }
    // A partner is an existing free half-edge (negative encoding), or
    // the marked sector of a new vertex. In the latter case its two
    // neighboring faces must both admit their extended chains.
    int best = -1, best_count = max_darts + max_words + 1, options[max_darts + max_words];
    for (int i = 0; i < a.count; i++) {
        int d = a.unpaired[i];
        int temp[max_darts + max_words], n = 0;
        for (int j = 0; j < a.count; j++) {
            int b = a.unpaired[j];
            if ((a.cell[d] & a.cell[b]) && pairable(a, d, b))
                temp[n++] = -b - 1;
        }
        if (n >= best_count)
            continue;
        auto next = trie[a.end_path[d]].after & trie[a.start_path[d]].before;
#ifdef Z_HOLE_BUDGET
        if (!a.fresh[a.hole[d]]) next=Mask{};
#endif
        for (int b = next.pop(); b >= 0; b = next.pop()) {
            Jobs ok = s.allows(b);
            if (ok && (!batched || (extension(a, d, b) & ok)))
                temp[n++] = b;
            if (n >= best_count)
                break;
        }
        if (n == 0)
            return;
        if (n < best_count) {
            best = d;
            best_count = n;
            copy_n(temp, n, options);
        }
    }
    for (int i = 0; i < best_count; i++) {
        State child = s;
        int b = options[i];
        if (b < 0)
            b = -b - 1;
        else {
            if (batched)
                child.live &= extension(a, best, b);
            child.pay(b);
            b = add(child, b);
        }
        link(child, best, b);
#ifdef Z_BREADTH_SAMPLE
        sample_child(child);
#else
#ifdef VERTEX_SPLIT
        if (i + 1 < best_count && donate_child(child))
            continue;
#endif
        visit(child);
        if (!(s.live & ~cut))
            return;
#endif
    }
}
int main(int argc, char **argv) {
    if (argc != 6)
        throw runtime_error("table first last cap output");
    read_data(argv[1]);
    int first = stoi(argv[2]), last = stoi(argv[3]);
    limit = stoull(argv[4]);
    if (string(argv[5]) != "-") {
        output.exceptions(ios::badbit | ios::failbit);
        output.open(argv[5]);
    }
    // The selected collar families come first. Every completed body
    // has a least such collar, which we orient once, up to reflection.
    lower = ~Jobs(0);
    for (int i = 0; i < first; ++i)
        lower &= required.at(i) | ~available.at(i);
    for (int i = first; i <= last; i++) {
        auto start = chrono::steady_clock::now();
        root_family = i;
        closed = nodes = weighted = fold_rejects = cut = 0;
        fill_n(visits, max_jobs, 0);
        State s;
        s.live = required.at(i);
        vector<int> init;
        bool ok = true;
        for (int w : root.at(i)) {
            s.pay(w);
            if (!s.live) {
                ok = false;
                break;
            }
            init.push_back(add(s, w));
        }
        if (ok) {
            for (int j = 0; j < int(init.size()); j++)
                link(s, init[j], prev_d[init[(j + 1) % init.size()]]);
            visit(s);
        }
        if (output.is_open())
            output.flush();
        cout << i << ' ' << nodes << ' ' << closed << ' ' << int(!cut) << ' '
             << chrono::duration<double>(chrono::steady_clock::now() - start).count();
        if (batched)
            cout << ' ' << required[i] << ' ' << cut << ' ' << weighted << ' ' << fold_rejects;
        cout << endl;
        lower &= required[i] | ~available[i];
    }
    return 0;
}
