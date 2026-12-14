// Necessary full-word Z collars for the residual pass-five search. For each
// orientation of a possible Z, intersect the rows supporting every visible
// prefix/suffix of its four vertex fans. Prefix/suffix around distinct faces
// use the same candidate collar. Partial contacts beyond those two arcs are
// deliberately relaxed. A forced Z can also narrow the words of its neighbors.
#pragma once
namespace h82_growth_z {
using Rows = std::bitset<4096>; // the residual table has 4,081 oriented rows
inline bool loaded = false;
inline WordSet zmask = 0;
inline std::array<int, 9> start{};
inline std::array<std::array<int, 5>, 9> rotation{};
inline std::array<std::array<WordSet, 5>, 512> read_domains{};
// [corner of Z][position in prefix 0..3, or suffix 4..7][rooted neighbor domain]
inline Rows matches[4][8][512], lengths[4][5][2];
inline Rows all_rows;
inline void load(const char *path) {
    if (!path)
        return;
    if (loaded)
        throw std::logic_error("Z support loaded twice");
    std::ifstream input(path);
    int n;
    if (!(input >> n) || n != 9 || words.size() != 9)
        throw std::runtime_error("wrong Z word table");
    std::vector<Ring> palette;
    for (int i = 0; i < n; ++i) {
        int m;
        input >> m;
        Ring w(m);
        for (auto &x : w)
            input >> x;
        palette.push_back(w);
    }
    for (int w = 0; w < n; ++w) {
        const auto &u = words[w];
        Ring oriented(u.a.begin(), u.a.begin() + u.n);
        if (u.n == 4 && u.a[0] != u.a[2]) {
            zmask |= WordSet(1) << w;
            int k = 0;
            while (u.a[k] != 6 || u.a[(k + 1) % 4] != 6)
                ++k;
            start[w] = k;
        }
        for (int j = 0; j < u.n; ++j) {
            auto it = std::find(palette.begin(), palette.end(), oriented);
            if (it == palette.end())
                throw std::logic_error("Z table rotation missing");
            rotation[w][j] = int(it - palette.begin());
            std::rotate(oriented.begin(), oriented.begin() + 1, oriented.end());
        }
    }
    for (int d = 1; d < 512; ++d) {
        int w = __builtin_ctz(d);
        for (int j = 0; j < 5; ++j) {
            read_domains[d][j] = read_domains[d & (d - 1)][j];
            if (j < words[w].n)
                read_domains[d][j] |= 1 << rotation[w][j];
        }
    }
    int count;
    if (!(input >> count) || count <= 0 || count > 4096)
        throw std::runtime_error("unsupported Z collar count");
    for (int row = 0; row < count; ++row) {
        all_rows.set(row);
        for (int k = 0; k < 4; ++k) {
            int m;
            input >> m;
            if (m < 2 || m > 4)
                throw std::runtime_error("invalid Z fan length");
            lengths[k][m][1].set(row);
            for (int p = 0; p <= m; ++p)
                lengths[k][p][0].set(row);
            for (int p = 0; p < m; ++p) {
                int id;
                input >> id;
                if (id < 0 || id >= 9)
                    throw std::runtime_error("invalid Z rooted word");
                matches[k][p][1 << id].set(row);
                matches[k][4 + m - p - 1][1 << id].set(row);
            }
        }
    }
    if (!input)
        throw std::runtime_error("truncated Z collar catalogue");
    for (int k = 0; k < 4; ++k)
        for (int p = 0; p < 8; ++p)
            for (int d = 1; d < 512; ++d)
                if (d & (d - 1))
                    matches[k][p][d] = matches[k][p][d & (d - 1)] | matches[k][p][d & -d];
    loaded = true;
}
struct Occ {
    int face, vertex_relative, slot;
};
struct Fan {
    std::array<Occ, 4> near;
    int n = 0;
    bool closed = false;
};
inline Fan visible(const Graph &g, const Face &center, int k) {
    Fan out;
    int x = center.v[k], p = center.v[(k + 3) % 4], q = center.v[(k + 1) % 4], begin = p;
    while (p != q && g.dir[x][p]) {
        int a = g.dir[x][p] - 1, fi = a / 8, j = a % 8;
        const auto &cycle = g.faces[fi].v;
        if (out.n >= 4)
            throw std::logic_error("overfull Z prefix");
        out.near[out.n] = {fi, j, out.n};
        ++out.n;
        p = cycle[(j + cycle.size() - 1) % cycle.size()];
    }
    out.closed = p == q;
    if (!out.closed)
        for (int slot = 4; q != begin && g.dir[q][x]; ++slot) {
            int a = g.dir[q][x] - 1, fi = a / 8;
            const auto &cycle = g.faces[fi].v;
            int j = (a % 8 + 1) % cycle.size();
            if (out.n >= 4)
                throw std::logic_error("overfull Z suffix");
            out.near[out.n++] = {fi, j, slot};
            q = cycle[(j + 1) % cycle.size()];
        }
    return out;
}
inline bool propagate(const Graph &g, WordSets &d, bool &changed) {
    if (!loaded)
        return true;
    for (int fi = 0; fi < int(g.faces.size()); ++fi) {
        WordSet allowed = d[fi] & zmask;
        if (!allowed)
            continue;
        const auto &f = g.faces[fi];
        std::array<Fan, 4> fans;
        for (int k = 0; k < 4; ++k)
            fans[k] = visible(g, f, k);
        struct Position {
            int k, slot, rel;
        };
        struct Neighbor {
            int face = -1, count = 0;
            std::array<Position, 2> pos;
        };
        std::array<Neighbor, 16> list;
        int nneighbors = 0;
        for (int k = 0; k < 4; ++k)
            for (int j = 0; j < fans[k].n; ++j) {
                Occ a = fans[k].near[j];
                int q = 0;
                while (q < nneighbors && list[q].face != a.face)
                    ++q;
                if (q == nneighbors) {
                    list[q].face = a.face;
                    ++nneighbors;
                }
                if (list[q].count >= 2)
                    throw std::logic_error("two faces share three vertices");
                list[q].pos[list[q].count++] = {k, a.slot, a.vertex_relative};
            }
        WordSet keep = d[fi] & ~zmask;
        const bool forced = !keep;
        std::array<WordSet, 16> supported{};
        for (WordSet candidates = allowed; candidates; candidates &= candidates - 1) {
            int w = __builtin_ctz(candidates);
            Rows pool = all_rows;
            // One placement of the source quadrilateral must serve every corner.
            for (int k = 0; k < 4; ++k) {
                const Fan &fan = fans[(k + start[w]) % 4];
                pool &= lengths[k][fan.n][fan.closed];
                for (int j = 0; j < fan.n; ++j) {
                    auto a = fan.near[j];
                    pool &= matches[k][a.slot][read_domains[d[a.face]][a.vertex_relative]];
                }
                if (pool.none())
                    break;
            }
            if (pool.none())
                continue;
            auto at = [&](Position p, int t) -> const Rows & {
                return matches[(p.k + 4 - start[w]) % 4][p.slot][1 << rotation[t][p.rel]];
            };
            // A neighbor across an edge is read twice, once at each endpoint.
            // The very same whole word must occupy both positions in one row.
            for (int q = 0; q < nneighbors; ++q) {
                const auto &h = list[q];
                WordSet dom = d[h.face];
                if (h.count == 2 && (dom & (dom - 1))) {
                    Rows both;
                    for (int v = dom; v; v &= v - 1) {
                        int t = __builtin_ctz(v);
                        both |= at(h.pos[0], t) & at(h.pos[1], t);
                    }
                    pool &= both;
                    if (pool.none())
                        break;
                }
            }
            if (pool.none())
                continue;
            keep |= 1 << w;
            if (!forced)
                continue;
            for (int q = 0; q < nneighbors; ++q) {
                const auto &h = list[q];
                for (int v = d[h.face] & ~supported[q]; v; v &= v - 1) {
                    int t = __builtin_ctz(v);
                    Rows support = pool & at(h.pos[0], t);
                    if (h.count == 2)
                        support &= at(h.pos[1], t);
                    if (support.any())
                        supported[q] |= 1 << t;
                }
            }
        }
        if (!keep)
            return false;
        if (keep != d[fi]) {
            d[fi] = keep;
            changed = true;
        }
        if (forced)
            for (int q = 0; q < nneighbors; ++q) {
                int n = list[q].face;
                WordSet reduced = d[n] & supported[q];
                if (!reduced)
                    return false;
                if (reduced != d[n]) {
                    d[n] = reduced;
                    changed = true;
                }
            }
    }
    return true;
}
} // namespace h82_growth_z
