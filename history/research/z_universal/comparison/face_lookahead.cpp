// Enumerate a face inventory by gluing whole facets. At every proposed
// attachment, check that both endpoint stars still have a possible completion.
// See face_lookahead.py for the on-disk input generated from the angle words.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

// A pass-Z body has V <= 60, degree <= 5, F <= 2V-4 and 2E <= 5V.
constexpr int cap = 300, face_cap = 116;
using FaceMask = unsigned __int128;
int first_face(FaceMask a) {
    uint64_t low = static_cast<uint64_t>(a);
    return low ? __builtin_ctzll(low) : 64 + __builtin_ctzll(static_cast<uint64_t>(a >> 64));
}
struct Star {
    int left, right, valence;
};
struct Tile {
    int family, size;
    std::array<int, 5> arc{};
    std::array<int, 5> w{}, cell{};
    int kind;
    std::vector<std::pair<int, int>> vertex_costs;
};
constexpr int resources =
    8; // numbers of 3-,4-,5-valent vertices, angle counts 3,4,5,6 and residual curvature
std::vector<std::pair<int, int>> role_info;
std::vector<int> role_index;
std::vector<std::vector<std::pair<int, int>>> demand;
std::array<int, resources> available{};

// Each inequality holds separately on every permitted vertex star.
// The parity exception follows since 60,60,120 is a degenerate link.
// Here r,p,b count remaining corners of 90,108,120 degrees.
bool fits_cone(int d3, int d4, int d5, int r, int p, int b) {
    if (2 * d3 + d4 < b || 3 * d3 + 3 * d4 + d5 < r + p + b || 5 * d3 + 3 * d4 + d5 < r + p + 2 * b ||
        6 * d3 + 4 * d4 + 2 * d5 < r + 2 * p + 2 * b)
        return false;
    if (!d4 && !r && !p && (b & 1))
        return false;
    const int pentas = available[5] / 5;
    if (pentas == 1 && p > d3 + d4 + d5)
        return false;
    if (pentas == 2 && (p > 2 * d3 + 2 * d4 + d5 || r + 2 * p + b > 5 * d3 + 4 * d4 + 2 * d5))
        return false;
    return true;
}
struct State {
    std::array<unsigned short, cap> role_used{};
    std::array<unsigned char, cap> needed_vertices{};
    std::array<unsigned short, resources> demanded{};
    bool feasible = true;
    std::array<unsigned short, cap> arc{};
    int n = 0, faces = 0;
    std::array<int, cap> word{}, cell{}, next{}, prev{}, face{}, twin{}, vertex{};
    std::array<int, face_cap> offset{};
    std::array<int, 4> remaining{};
};
std::vector<Star> stars;
std::vector<Tile> tiles;
std::vector<std::vector<int>> intersects;
std::vector<std::vector<int>> darts_by_word;
int v_goal, minimum;
uint64_t nodes, closed;
std::ofstream output;

void load(std::istream &in) {
    int nw, nm, nt;
    in >> nw >> nm >> nt;
    stars.resize(nw);
    int ignored;
    for (auto &s : stars)
        in >> s.left >> s.right >> s.valence >> ignored;
    intersects.assign(nm, std::vector<int>(nm));
    for (auto &row : intersects)
        for (int &x : row)
            in >> x;
    tiles.resize(nt);
    darts_by_word.resize(nw * nw);
    for (int i = 0; i < nt; ++i) {
        auto &t = tiles[i];
        in >> t.family >> ignored >> t.size;
        for (int j = 0; j < t.size; ++j) {
            in >> t.w[j] >> t.cell[j];
        }
        darts_by_word[t.w[0] * nw + t.w[1]].push_back(i);
    }
    if (!in)
        throw std::runtime_error("invalid collar table");
}
// Only use collars with index at least that of the root. Every body has
// a least incident collar in the required face or vertex class.
bool fits(const State &s, const Tile &t) { return t.family >= minimum && s.remaining[t.kind] > 0; }
// A complete vertex of a given kind supplies only m copies of each rooted role.
void require_vertices(State &s, int kind, int count) {
    const int add = count - s.needed_vertices[kind];
    if (add <= 0)
        return;
    s.needed_vertices[kind] = count;
    for (auto [i, cost] : demand[kind]) {
        s.demanded[i] += add * cost;
        if (s.demanded[i] > available[i])
            s.feasible = false;
    }
}
int attach(State &s, int id) {
    auto &t = tiles[id];
    int base = s.n, f = s.faces++;
    s.offset[f] = base;
    --s.remaining[t.kind];
    {
        for (int j = 0; j < t.size; ++j) {
            int r = role_index[t.w[j]];
            auto [kind, multiplicity] = role_info[r];
            if (++s.role_used[r] > multiplicity * s.needed_vertices[kind])
                require_vertices(s, kind, s.needed_vertices[kind] + 1);
        }
        // Each face is simple, so its corners with the same star are distinct.
        for (auto [kind, n] : t.vertex_costs)
            require_vertices(s, kind, n);
    }
    for (int j = 0; j < t.size; ++j) {
        int d = base + j;
        s.next[d] = base + (j + 1) % t.size;
        s.prev[d] = base + (j + t.size - 1) % t.size;
        s.arc[d] = t.arc[j];
        s.word[d] = t.w[j];
        s.cell[d] = t.cell[j];
        s.face[d] = f;
        s.twin[d] = -1;
    }
    s.n += t.size;

    return base;
}
bool compatible(const State &s, int a, int b) {
    return s.face[a] != s.face[b] && stars[s.word[a]].left == s.word[s.next[b]] &&
           stars[s.word[b]].left == s.word[s.next[a]] && intersects[s.cell[a]][s.cell[b]];
}
void sew(State &s, int a, int b) {
    s.twin[a] = b;
    s.twin[b] = a;
}

// Consecutive sectors already identified at a vertex.
struct Part {
    int first, last, length;
};
int congruent[160][160];
// An arc is an oriented side with endpoint stars a,b and a fold mask.
// reach[k] records the incoming sides reachable across k additional sectors.
// Every such target has the same head word, so indices are local to that word.
struct Arc {
    int a, b, mask, slot;
    std::vector<int> step;
    std::array<std::vector<uint64_t>, 5> reach;
    std::array<int, 5> head{};
};
std::vector<Arc> arcs;
std::array<int, cap> need, gap, finish;
bool continues(int outgoing, int incoming, int extra) {
    if (arcs[outgoing].head[extra] != arcs[incoming].b)
        return false;
    int slot = arcs[incoming].slot;
    return (arcs[outgoing].reach[extra][slot / 64] >> (slot % 64)) & 1;
}
void prepare_paths() {
    const int nw = stars.size();
    std::vector<int> width(nw);
    std::map<std::tuple<int, int, int>, int> ids;
    for (auto &t : tiles)
        for (int j = 0; j < t.size; ++j) {
            int a = t.w[j], b = t.w[(j + 1) % t.size], mask = t.cell[j];
            auto [it, fresh] = ids.emplace(std::make_tuple(a, b, mask), arcs.size());
            if (fresh)
                arcs.push_back({a, b, mask, width[b]++, {}, {}, {}});
            t.arc[j] = it->second;
        }
    if (arcs.size() > 65535)
        throw std::runtime_error("arc exceeds uint16");
    // For k=0, two sides must glue directly, with reversed orientation.
    // For each possible face across this side, move to its next side
    // at the vertex. These successors generate all longer paths.
    for (auto &a : arcs) {
        const int head = stars[a.a].left;
        a.head[0] = head;
        const int key = stars[a.b].right * nw + head;
        std::set<int> next;
        a.reach[0].resize((width[head] + 63) / 64, 0);
        for (int i : darts_by_word[key]) {
            const auto &t = tiles[i];
            if (!intersects[a.mask][t.cell[0]])
                continue;
            const int slot = arcs[t.arc[0]].slot;
            a.reach[0][slot / 64] |= uint64_t(1) << (slot % 64);
            next.insert(t.arc[1]);
        }
        a.step.assign(next.begin(), next.end());
    }
    for (int n = 1; n <= 4; ++n)
        for (auto &a : arcs) {
            int head = a.a;
            for (int k = 0; k <= n; ++k)
                head = stars[head].left;
            a.head[n] = head;
            auto &row = a.reach[n];
            row.resize((width[head] + 63) / 64, 0);
            for (int b : a.step) {
                const auto &r = arcs[b].reach[n - 1];
                for (int j = 0; j < (int)row.size(); ++j)
                    row[j] |= r[j];
            }
        }
}
bool path(const State &s, Part a, Part b, int gap) {
    int da = a.last, db = s.prev[b.first];
    if (gap == 0 && s.face[da] == s.face[db])
        return false;
    return continues(s.arc[da], s.arc[db], gap);
}
void prepare_shifts() {
    if (stars.size() > 160)
        throw std::runtime_error("word overflow");
    for (int w = 0; w < (int)stars.size(); ++w) {
        int rot = w;
        for (int j = 0; j < stars[w].valence; ++j) {
            congruent[w][rot] |= 1 << j;
            rot = stars[rot].left;
        }
    }
}
// If two paths eventually lie at the same vertex, some cyclic shift of
// the star leaves two gaps whose required lengths both admit completions.
bool maymerge(const State &s, Part a, Part b) {
    const int v = stars[s.word[a.first]].valence;
    int shifts = congruent[s.word[a.first]][s.word[b.first]];
    if (!shifts || a.length + b.length > v)
        return false;
    for (int k = a.length; k <= v - b.length; ++k)
        if (shifts & (1 << k)) {
            if (!path(s, a, b, k - a.length))
                continue;
            if (!path(s, b, a, v - b.length - k))
                continue;
            return true;
        }
    return false;
}
// For each star take a greedy set of pairwise incompatible paths. Any
// completion needs at least one vertex per selected path, plus sealed ones.
bool force_stars(State &s, Part parts[], int nv) {
    int next[cap];
    int heads[40];
    std::fill_n(heads, demand.size(), -1);
    int lower[40] = {};
    for (int i = 0; i < nv; ++i) {
        Part &a = parts[i];
        const int k = role_info[role_index[s.word[a.first]]].first;
        if (a.length < stars[s.word[a.first]].valence) {
            if (!path(s, a, a, stars[s.word[a.first]].valence - a.length))
                return false;
            int p = heads[k];
            while (p >= 0 && !maymerge(s, parts[p], a))
                p = next[p];
            if (p >= 0)
                continue;
            next[i] = heads[k];
            heads[k] = i;
        }
        ++lower[k];
    }
    for (int k = 0; k < (int)demand.size(); ++k)
        if (lower[k] > s.needed_vertices[k]) {
            require_vertices(s, k, lower[k]);
            if (!s.feasible)
                return false;
        }
    auto rem = [&s](int j) { return available[j] - s.demanded[j]; };
    return fits_cone(rem(0), rem(1), rem(2), rem(4), rem(5), rem(6));
}
bool stabilize(State &s, int &nv) {
    Part parts[cap];
    while (true) {
        nv = 0;
        std::fill_n(s.vertex.begin(), s.n, -1);
        int forced_a = -1, forced_b = -1, sealed = 0;
        // The known sectors at a vertex form a path or a complete cycle.
        for (int pass = 0; pass < 2; ++pass)
            for (int first = 0; first < s.n; ++first) {
                if (s.vertex[first] >= 0 || (!pass && s.twin[s.prev[first]] >= 0))
                    continue;
                int d = first, length = 0;
                FaceMask faces = 0;
                bool open = false;
                int valence = stars[s.word[first]].valence;
                do {
                    if (s.vertex[d] >= 0 || ++length > valence)
                        return false;
                    FaceMask f = FaceMask(1) << s.face[d];
                    if (faces & f)
                        return false;
                    faces |= f;
                    s.vertex[d] = nv;
                    if (s.twin[d] < 0) {
                        open = true;
                        break;
                    }
                    d = s.next[s.twin[d]];
                } while (d != first);
                if (!open) {
                    if (length != valence || ++sealed > v_goal)
                        return false;
                } else if (length == valence) {
                    int b = s.prev[first];
                    if (s.twin[b] >= 0 || !compatible(s, d, b))
                        return false;
                    forced_a = d;
                    forced_b = b;
                }
                parts[nv] = {first, d, length};
                ++nv;
            }
        if (forced_a >= 0) {
            sew(s, forced_a, forced_b);
            continue;
        }
        if (!force_stars(s, parts, nv))
            return false;
        for (int i = 0; i < nv; ++i) {
            Part &a = parts[i];
            const int left = stars[s.word[a.first]].valence - a.length;
            if (left) {
                gap[a.last] = left - 1;
                need[a.last] = s.arc[s.prev[a.first]];
                finish[s.prev[a.first]] = a.last;
            }
        }
        // Two different maximal facets sharing two vertices must share the
        // edge joining them, with opposite orientations on their boundaries.
        std::array<FaceMask, cap> incident{};
        for (int d = 0; d < s.n; ++d)
            incident[s.vertex[d]] |= FaceMask(1) << s.face[d];
        for (int f = 0; f < s.faces && forced_a < 0; ++f) {
            FaceMask seen = 0;
            std::array<int, face_cap> prior{};
            int start = s.offset[f], d = start;
            do {
                auto others = incident[s.vertex[d]] & ~((FaceMask(1) << (f + 1)) - 1);
                auto repeated = seen & others;
                while (repeated) {
                    int g = first_face(repeated);
                    repeated &= repeated - 1;
                    int e = prior[g];
                    if (e < 0)
                        return false;
                    int a = s.next[e] == d ? e : s.next[d] == e ? d : -1;
                    if (a < 0)
                        return false;
                    int b = s.offset[g], stop = b;
                    do {
                        if (s.vertex[b] == s.vertex[s.next[a]] && s.vertex[s.next[b]] == s.vertex[a])
                            break;
                        b = s.next[b];
                    } while (b != stop);
                    if (s.vertex[b] != s.vertex[s.next[a]] || s.vertex[s.next[b]] != s.vertex[a])
                        return false;
                    if (s.twin[a] != b) {
                        if (s.twin[a] >= 0 || s.twin[b] >= 0 || !compatible(s, a, b))
                            return false;
                        forced_a = a;
                        forced_b = b;
                    }
                    prior[g] = -1;
                }
                auto fresh = others & ~seen;
                while (fresh) {
                    int g = first_face(fresh);
                    fresh &= fresh - 1;
                    prior[g] = d;
                }
                seen |= others;
                d = s.next[d];
            } while (d != start);
        }
        if (forced_a < 0)
            return true;
        sew(s, forced_a, forced_b);
    }
}

void visit(State &s) {
    if (!s.feasible)
        return;
    auto rem = [&s](int j) { return available[j] - s.demanded[j]; };
    if (!fits_cone(rem(0), rem(1), rem(2), rem(4), rem(5), rem(6)))
        return;

    if (nodes == std::numeric_limits<uint64_t>::max())
        throw std::overflow_error("gluing node count overflow");
    ++nodes;
    int vertices;
    if (!stabilize(s, vertices))
        return;
    int best = -1;
    std::vector<int> options;
    const int nw = stars.size();
    for (int d = 0; d < s.n; ++d)
        if (s.twin[d] < 0) {
            std::vector<int> choices;
            for (int b = 0; b < s.n; ++b)
                if (s.twin[b] < 0 && compatible(s, d, b))
                    choices.push_back(-1 - b);
            int key = stars[s.word[s.next[d]]].right * nw + stars[s.word[d]].left;
            // The new sector at each endpoint leaves exactly gap[d] or
            // gap[other] more sectors. Test both before counting this choice.
            int other = finish[d];
            for (int t : darts_by_word[key]) {
                const Tile &f = tiles[t];
                if (!intersects[s.cell[d]][f.cell[0]])
                    continue;
                if (!continues(f.arc[1], need[d], gap[d]))
                    continue;
                if (!continues(s.arc[other], f.arc[f.size - 1], gap[other]))
                    continue;
                if (fits(s, f))
                    choices.push_back(t);
            }
            if (choices.empty())
                return;
            if (best < 0 || choices.size() < options.size()) {
                best = d;
                options = std::move(choices);
            }
        }
    if (best < 0) {
        if (vertices != v_goal || vertices - s.n / 2 + s.faces != 2)
            return;
        for (int n : s.remaining)
            if (n)
                return;
        if (closed == std::numeric_limits<uint64_t>::max())
            throw std::overflow_error("rooted closure count overflow");
        ++closed;
        {
            for (int f = 0; f < s.faces; ++f) {
                if (f)
                    output << ' ';
                int d = s.offset[f], i = 0;
                do {
                    if (i)
                        output << ',';
                    output << s.vertex[d] << '/' << s.word[d];
                    d = s.next[d];
                    ++i;
                } while (d != s.offset[f]);
            }
            output << '\n';
        }
        return;
    }
    for (int m : options) {
        State child = s;
        int b = m < 0 ? -1 - m : attach(child, m);
        sew(child, best, b);
        visit(child);
    }
}
int main(int argc, char **argv) {
    if (argc != 5)
        throw std::runtime_error("expected table inventory root-count output");
    std::ifstream in(argv[1]);
    load(in);
    std::ifstream bounds(argv[2]);
    const int roots = std::stoi(argv[3]);
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output.open(argv[4]);
    std::array<int, 4> targets{};
    for (int &n : targets)
        bounds >> n;
    int sizes = 3 * targets[0] + 4 * (targets[1] + targets[2]) + 5 * targets[3];
    if (sizes > cap || sizes % 2 || targets[0] + targets[1] + targets[2] + targets[3] > face_cap)
        throw std::runtime_error("inventory exceeds capacity");
    std::vector<int> kinds;
    int nf;
    bounds >> nf;
    if (!bounds || nf < roots || roots <= 0)
        throw std::runtime_error("invalid root range");
    kinds.resize(nf);
    for (int &k : kinds) {
        bounds >> k;
        if (k < 0 || k >= 4 || !targets[k])
            throw std::runtime_error("invalid face type");
    }
    for (auto &t : tiles)
        t.kind = kinds.at(t.family);
    int nr = 0, nk = 0;
    bounds >> nr >> nk;
    if (nr <= 0 || nr > cap || nk <= 0 || nk > 40)
        throw std::runtime_error("invalid vertex bound dimensions");
    for (int &n : available)
        bounds >> n;
    role_index.resize(stars.size());
    for (int &r : role_index) {
        bounds >> r;
        if (r < 0 || r >= nr)
            throw std::runtime_error("invalid role index");
    }
    role_info.resize(nr);
    for (auto &[k, m] : role_info) {
        bounds >> k >> m;
        if (k < 0 || k >= nk || m < 1 || m > 5)
            throw std::runtime_error("invalid vertex role");
    }
    demand.resize(nk);
    for (auto &list : demand)
        for (int i = 0; i < resources; ++i) {
            int n = 0;
            bounds >> n;
            if (n < 0 || n > 6)
                throw std::runtime_error("invalid vertex demand");
            if (n)
                list.emplace_back(i, n);
        }
    if (!bounds)
        throw std::runtime_error("incomplete vertex bound table");
    for (auto &t : tiles) {
        std::array<int, cap> seen{};
        for (int j = 0; j < t.size; ++j)
            ++seen[role_info[role_index[t.w[j]]].first];
        for (int k = 0; k < nk; ++k)
            if (seen[k] > 1)
                t.vertex_costs.emplace_back(k, seen[k]);
    }
    v_goal = available[0] + available[1] + available[2];
    if (v_goal < 4 || v_goal > 60)
        throw std::runtime_error("invalid vertex target");
    prepare_paths();
    prepare_shifts();
    std::set<int> done;
    for (int t = 0; t < (int)tiles.size(); ++t) {
        const auto &tile = tiles[t];
        if (tile.family >= roots || !done.insert(tile.family).second)
            continue;
        minimum = tile.family;
        nodes = closed = 0;
        auto start = std::chrono::steady_clock::now();
        State s;
        s.remaining = targets;
        attach(s, t);
        visit(s);
        double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::cout << minimum << ' ' << nodes << ' ' << closed << ' ' << seconds << std::endl;
    }
    output.close();
}
