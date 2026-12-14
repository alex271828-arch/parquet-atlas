// An incompletely typed pentagon must still match a SINGLE residual angular
// belt at all five of its vertices. Each observed sector admits every angle
// of its current whole-face domain. This deliberately relaxes correlations
// between corner choices; an empty intersection is a sound exclusion.
// Include after the project Graph, words and Ring declarations.
#pragma once

namespace h82_p_support {
using SmallFan = std::array<unsigned char, 4>;
struct Fan {
    SmallFan angles{};
    int size = 0;
};
using Belt = std::array<Fan, 5>;
using Block = std::array<std::uint64_t, 5>;
using Masks = std::vector<Block>;
inline std::vector<Belt> belts;
inline std::unordered_map<std::uint32_t, Masks> cache;
inline std::array<std::array<unsigned char, 5>, 512> corner{};

inline void init(const std::string &table) {
    std::ifstream input(table);
    int n;
    if (!(input >> n) || n <= 0)
        throw std::invalid_argument("unreadable pentagon belt table: " + table);
    belts.assign(n, {});
    cache.clear();
    corner = {};
    for (auto &row : belts)
        for (auto &fan : row) {
            if (!(input >> fan.size) || fan.size < 2 || fan.size > 4)
                throw std::invalid_argument("invalid pentagon fan length");
            for (int i = 0; i < fan.size; ++i) {
                int label;
                if (!(input >> label) || label < 3 || label > 6)
                    throw std::invalid_argument("invalid pentagon sector");
                fan.angles[i] = 1u << (label - 3);
            }
        }
    if (words.size() != 9)
        throw std::logic_error("call pentagon support after load_words()");
    for (int d = 1; d < 512; ++d)
        for (int w = 0; w < 9; ++w)
            if (d & (1 << w))
                for (int j = 0; j < words[w].n; ++j)
                    corner[d][j] |= 1u << (words[w].a[j] - 3);
}

struct Trace {
    SmallFan sectors{};
    int length = 0, prefix = 0;
    bool closed = false;
    std::uint32_t key() const {
        std::uint32_t h = 2 * (5 * length + prefix) + closed;
        for (int a : sectors)
            h = (h << 4) | a;
        return h;
    }
    bool supports(const Fan &fan) const {
        if (fan.size < length || (closed && fan.size != length))
            return false;
        for (int j = 0; j < length; ++j) {
            int k = j < prefix ? j : fan.size - length + j;
            if (!(sectors[j] & fan.angles[k]))
                return false;
        }
        return true;
    }
};
inline const Masks &support(const Trace &t) {
    auto [it, fresh] = cache.try_emplace(t.key());
    Masks &m = it->second;
    if (fresh) {
        m.resize((belts.size() + 63) / 64);
        for (size_t i = 0; i < belts.size(); ++i)
            for (int j = 0; j < 5; ++j)
                if (t.supports(belts[i][j]))
                    m[i / 64][j] |= std::uint64_t(1) << (i % 64);
    }
    return m;
}
template <class Domains> bool possible(const Graph &g, const Domains &d) {
    if (belts.empty())
        throw std::logic_error("uninitialized pentagon belt table");
    for (size_t f = 1; f < g.faces.size(); ++f) {
        const Ring &p = g.faces[f].v;
        if (p.size() != 5)
            continue;
        std::array<const Masks *, 5> tests;
        for (int k = 0; k < 5; ++k) {
            int v = p[k], left = p[(k + 4) % 5], right = p[(k + 1) % 5], start = left;
            Trace t;
            while (left != right && g.dir[v][left]) {
                int dart = g.dir[v][left] - 1, j = dart % 8, i = dart / 8;
                if (t.length == 4)
                    return false;
                t.sectors[t.length++] = corner[d[i]][j];
                const Ring &q = g.faces[i].v;
                left = q[(j + q.size() - 1) % q.size()];
            }
            t.prefix = t.length;
            t.closed = left == right;
            if (!t.closed) {
                while (right != start && g.dir[right][v]) {
                    int dart = g.dir[right][v] - 1, i = dart / 8;
                    const Ring &q = g.faces[i].v;
                    int j = (dart % 8 + 1) % q.size();
                    if (t.length == 4)
                        return false;
                    t.sectors[t.length++] = corner[d[i]][j];
                    right = q[(j + 1) % q.size()];
                }
                std::reverse(t.sectors.begin() + t.prefix, t.sectors.begin() + t.length);
            }
            tests[k] = &support(t);
        }
        bool found = false;
        for (size_t b = 0; b < tests[0]->size() && !found; ++b) {
            std::uint64_t common = (*tests[0])[b][0];
            for (int j = 1; j < 5 && common; ++j)
                common &= (*tests[j])[b][j];
            found = common != 0;
        }
        if (!found)
            return false;
    }
    return true;
}
} // namespace h82_p_support
