// Exhaustive membership of a given angular map in a supplied simple host.
// Input and witness format are implemented by parquet_icosa_archive.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

using namespace std;
using Mask = unsigned;
using Cover = uint64_t;
struct Face {
    int kind;
    vector<int> ring;
    Cover vertices = 0;
};
struct Host {
    int n;
    Mask all;
    int max_degree = 0;
    array<Mask, 12> adj{}, distance_two{};
    vector<array<int, 12>> automorphisms;
};
int count(Mask x) { return __builtin_popcount(x); }
int lowbit(Mask x) { return __builtin_ctz(x); }
Mask bit(int x) { return 1u << x; }
pair<int, int> edge(int x, int y) { return minmax(x, y); }

struct Solver {
    const Host &h;
    vector<Face> faces;
    set<pair<int, int>> edges;
    vector<int> rectangles, selected, answer_owners;
    array<int, 12> image{};
    vector<Mask> groups;
    vector<pair<int, int>> remaining;
    array<array<Mask, 12>, 12> links{};
    int physical_n = 0, sites = 0;
    unsigned long long covers = 0, placements = 0;
    explicit Solver(const Host &host) : h(host) {}
    void init() {
        for (int i = 0; i < int(faces.size()); i++) {
            const Face &f = faces[i];
            if (f.kind == 5)
                selected.push_back(i);
            if (f.kind == 4)
                rectangles.push_back(i);
            for (size_t j = 0; j < f.ring.size(); j++)
                edges.insert(edge(f.ring[j], f.ring[(j + 1) % f.ring.size()]));
            physical_n = max(physical_n, 1 + *max_element(f.ring.begin(), f.ring.end()));
        }
    }
    bool search() {
        if (physical_n > 60 || int(selected.size()) > h.n)
            return false;
        Cover covered = 0;
        for (int i : selected)
            covered |= faces[i].vertices;
        vector<Cover> suffix(rectangles.size() + 1, 0);
        for (int i = int(rectangles.size()) - 1; i >= 0; i--)
            suffix[i] = suffix[i + 1] | faces[rectangles[i]].vertices;
        return choose(0, covered, suffix);
    }
    // Each unselected rectangle can absorb at most four still-uncovered vertices.
    // Vertices outside all remaining rectangles must keep individual sites.
    bool choose(int start, Cover covered, const vector<Cover> &suffix) {
        int size = int(selected.size());
        int uncovered = physical_n - __builtin_popcountll(covered);
        if (size + uncovered <= h.n && place_cover())
            return true;
        if (size >= h.n ||
            size + physical_n - __builtin_popcountll(covered | suffix[start]) > h.n ||
            size + (uncovered + 3) / 4 > h.n)
            return false;
        for (int i = start; i < int(rectangles.size()); i++) {
            selected.push_back(rectangles[i]);
            if (choose(i + 1, covered | faces[rectangles[i]].vertices, suffix))
                return true;
            selected.pop_back();
        }
        return false;
    }
    bool place_cover() {
        covers++;
        sites = int(selected.size());
        groups.assign(physical_n, 0);
        auto non_rims = edges;
        for (int s = 0; s < sites; s++) {
            const auto &r = faces[selected[s]].ring;
            for (int j = 0; j < int(r.size()); j++) {
                groups[r[j]] |= bit(s);
                non_rims.erase(edge(r[j], r[(j + 1) % r.size()]));
            }
        }
        for (Mask &g : groups) {
            if (!g)
                g = bit(sites++);
        }
        assert(sites <= h.n);
        remaining.assign(non_rims.begin(), non_rims.end());
        for (auto &row : links)
            row.fill(0);
        auto require = [&](int a, int b, Mask strength) {
            links[a][b] = links[b][a] = max(links[a][b], strength);
        };
        // At a shared corner the owner must touch every member in the host.
        // Two selected polygons therefore force adjacency; three force all
        // three pairwise host distances to be at most two.
        for (Mask g : groups) {
            if (count(g) > 3)
                return false;
            for (Mask k = g; k; k &= k - 1)
                for (Mask j = k & (k - 1); j; j &= j - 1)
                    require(lowbit(k), lowbit(j), count(g) == 2 ? 2 : 1);
        }
        for (auto [a, b] : remaining)
            if (count(groups[a]) == 1 && count(groups[b]) == 1)
                require(lowbit(groups[a]), lowbit(groups[b]), 2);
        for (int i = 0; i < sites; i++) {
            int degree = 0;
            for (int j = 0; j < sites; j++)
                degree += links[i][j] == 2;
            if (degree > h.max_degree)
                return false;
        }
        image.fill(-1);
        array<Mask, 12> domain{};
        domain.fill(h.all);
        vector<int> stabilizer(h.automorphisms.size());
        iota(stabilizer.begin(), stabilizer.end(), 0);
        return embed(0, domain, stabilizer);
    }
    bool embed(int assigned, array<Mask, 12> domain, const vector<int> &stabilizer) {
        placements++;
        if (assigned == sites) {
            vector<Mask> owner(physical_n);
            for (int v = 0; v < physical_n; v++) {
                Mask group = groups[v], available = 0, centers = h.all;
                for (Mask k = group; k; k &= k - 1) {
                    int t = image[lowbit(k)];
                    available |= bit(t);
                    centers &= h.adj[t] | bit(t);
                }
                owner[v] = available & centers;
                if (!owner[v])
                    return false;
            }
            return assign_owners(owner);
        }
        int next = -1, best = 0;
        for (int i = 0; i < sites; i++)
            if (image[i] < 0) {
                if (!domain[i])
                    return false;
                int score = -100 * count(domain[i]);
                for (int j = 0; j < sites; j++)
                    if (image[j] < 0)
                        score += links[i][j];
                if (next < 0 || score > best) {
                    next = i;
                    best = score;
                }
            }
        // Choices in one orbit under the pointwise stabilizer of the previous
        // images have bijective sets of completions.
        for (Mask options = domain[next]; options;) {
            int t = lowbit(options);
            options &= options - 1;
            vector<int> fixed;
            for (int a : stabilizer) {
                int y = h.automorphisms[a][t];
                options &= ~bit(y);
                if (y == t)
                    fixed.push_back(a);
            }
            image[next] = t;
            auto d = domain;
            for (int j = 0; j < sites; j++)
                if (image[j] < 0) {
                    d[j] &= ~bit(t);
                    if (links[next][j] == 2)
                        d[j] &= h.adj[t];
                    if (links[next][j] == 1)
                        d[j] &= h.distance_two[t];
                }
            if (embed(assigned + 1, d, fixed))
                return true;
            image[next] = -1;
        }
        return false;
    }
    Mask neighbors(Mask a) const {
        Mask m = 0;
        for (; a; a &= a - 1)
            m |= h.adj[lowbit(a)];
        return m;
    }
    // Propagate adjacency of owners along the surviving original edges, then
    // exhaust the smallest nonsingleton domain if propagation stalls.
    bool assign_owners(vector<Mask> domain) {
        bool changed = true;
        while (changed) {
            changed = false;
            for (auto [u, v] : remaining) {
                Mask a = domain[u] & neighbors(domain[v]);
                Mask b = domain[v] & neighbors(a);
                if (!a || !b)
                    return false;
                changed |= a != domain[u] || b != domain[v];
                domain[u] = a;
                domain[v] = b;
            }
        }
        // Choices at vertices incident to no surviving edge are independent.
        int next = -1;
        for (auto [u, v] : remaining)
            for (int i : {u, v})
                if (count(domain[i]) > 1 && (next < 0 || count(domain[i]) < count(domain[next])))
                    next = i;
        if (next < 0) {
            answer_owners.resize(physical_n);
            for (int i = 0; i < physical_n; i++)
                answer_owners[i] = lowbit(domain[i]);
            return true;
        }
        for (Mask k = domain[next]; k; k &= k - 1) {
            domain[next] = bit(lowbit(k));
            if (assign_owners(domain))
                return true;
        }
        return false;
    }
};

extern "C" Host *placement_host(int n, const int *adj, int count_automorphisms,
                                const int *automorphisms) {
    assert(0 < n && n <= 12);
    Host *h = new Host{};
    h->n = n;
    h->all = bit(n) - 1;
    for (int i = 0; i < n; i++) {
        h->adj[i] = adj[i];
        h->max_degree = max(h->max_degree, count(h->adj[i]));
    }
    for (int i = 0; i < n; i++) {
        h->distance_two[i] = h->adj[i];
        for (Mask k = h->adj[i]; k; k &= k - 1)
            h->distance_two[i] |= h->adj[lowbit(k)];
    }
    h->automorphisms.resize(count_automorphisms);
    for (auto &p : h->automorphisms)
        for (int i = 0; i < n; i++)
            p[i] = *automorphisms++;
    return h;
}
extern "C" void release_host(Host *h) { delete h; }

// 'data' repeats (face kind, ring length, ring vertices) in input face order.
// Witness entries are the selected face indices, the site image (selected
// faces first, then uncovered vertices in numeric order), and corner owners.
extern "C" bool placement_find(const Host *h, int faces, const int *data, int *witness,
                               unsigned long long *statistics) {
    Solver s(*h);
    for (int i = 0; i < faces; i++) {
        Face f;
        f.kind = *data++;
        int n = *data++;
        f.ring.assign(data, data + n);
        data += n;
        for (int v : f.ring) {
            assert(0 <= v && v < 60);
            f.vertices |= Cover(1) << v;
        }
        s.faces.push_back(f);
    }
    s.init();
    bool yes = s.search();
    statistics[0] = s.covers;
    statistics[1] = s.placements;
    if (yes) {
        *witness++ = int(s.selected.size());
        for (int i : s.selected)
            *witness++ = i;
        *witness++ = s.sites;
        for (int i = 0; i < s.sites; i++)
            *witness++ = s.image[i];
        for (int i : s.answer_owners)
            *witness++ = i;
    }
    return yes;
}
