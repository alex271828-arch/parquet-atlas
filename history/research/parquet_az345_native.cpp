// Native consumer for plantri spherical maps. Every accepted angle-map orbit
// reaches the callback exactly once. Count-only mode never builds a record.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include "parquet_az345_zrings.hpp"
#include "parquet_az345_host_hinges.hpp"

#ifdef AZ345_FILTER
#include "parquet_az345_native_filter.hpp"
#endif

namespace {
using Ring = std::vector<int>;
using FaceList = std::vector<Ring>;
using Word = std::array<int, 4>;
using Transform = std::array<int, 8>; // source quadrangle, then its seven word images
using Action = std::vector<Transform>;
constexpr std::array<Word, 7> words = {
    {{3, 3, 6, 6}, {3, 6, 3, 6}, {3, 6, 6, 3}, {4, 4, 4, 4}, {6, 3, 3, 6}, {6, 3, 6, 3}, {6, 6, 3, 3}}};
constexpr std::array<int, 7> angle = {0, 0, 0, 60, 90, 108, 120};
// Use base 10^18 limbs to ensure that long runs cannot silently wrap a count.
struct Count {
    std::vector<uint64_t> limbs{0};
    void increment() {
        for (auto &v : limbs) {
            if (++v < 1000000000000000000ULL)
                return;
            v = 0;
        }
        limbs.push_back(1);
    }
    std::string str() const {
        std::string value = std::to_string(limbs.back());
        for (size_t k = limbs.size() - 1; k > 0; --k) {
            std::string s = std::to_string(limbs[k - 1]);
            value += std::string(18 - s.size(), '0') + s;
        }
        return value;
    }
};
Count hosts, productive, candidates;
Count nodes, z_pruned, z_pruned_early;
Count hinge_pruned, hinge_pruned_early;
std::array<Count, 4> families;
const auto start = std::chrono::steady_clock::now();
const bool prune_z = []() {
    const char *v = std::getenv("AZ345_NO_Z_PRUNE");
    return !v || std::string(v) != "1";
}();
const bool prune_hinges = [] {
    const char *v = std::getenv("AZ345_HOST_HINGES");
    return v && std::string(v) == "1";
}();
size_t samples_left = [] {
    const char *v = std::getenv("AZ345_RAW_SAMPLE");
    return v ? static_cast<size_t>(std::stoull(v)) : 0;
}();

struct Quad {
    Word v{};
    int face = 0;
    uint64_t mask = 0;
    int score = 0;
};

struct VariableSector {
    int slot, corner;
    const std::array<az345_rings::Mask, 4> *support;
};
struct ZOrientation {
    az345_rings::Mask fixed{};
    std::vector<VariableSector> variable;
    int blocks = 0;
    bool admits(const Ring &colors, int assigned) const {
        for (int b = 0; b < blocks; ++b) {
            uint64_t available = fixed[b];
            for (const auto &s : variable) {
                if (!available || s.slot >= assigned)
                    break;
                int label = words[colors[s.slot]][s.corner];
                available &= (*s.support)[label - 3][b];
            }
            if (available)
                return true;
        }
        return false;
    }
};

class Decoration {
    FaceList faces, corner_words;
    std::vector<Quad> quads;
    Ring totals, colors;
    std::vector<Action> actions;
    std::vector<std::array<ZOrientation, 4>> orientations;
    std::vector<Ring> affected;
    az345_host_hinges::Tests hinge_tests;
    bool produced = false;

    bool hinge_prefix(int assigned) const {
        if (hinge_tests.admits(assigned, colors, words)) return true;
        hinge_pruned.increment();
        if (assigned < int(quads.size())) hinge_pruned_early.increment();
        return false;
    }

    // Use one order throughout the host; canonical_prefix then uses exactly
    // that order for every image. Prefer to complete an already started collar.
    void order_quads() {
        const int n = static_cast<int>(quads.size());
        if (n < 2)
            return;
        // Euler gives 2Q <= sum (len(f)-2) = 2V-4, and V <= 60.
        if (n > 58)
            throw std::logic_error("quadrangle bound exceeded");
        uint64_t assigned = 0;
        std::vector<uint64_t> neighbors(n, 0);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (quads[i].mask & quads[j].mask)
                    neighbors[i] |= uint64_t(1) << j;
        std::vector<Quad> ordered;
        ordered.reserve(n);
        for (int step = 0; step < n; ++step) {
            std::tuple<int, int, int, int> best_rank{-1, -1, -n - 1, -1};
            int best = -1;
            for (int i = 0; i < n; ++i) {
                uint64_t bit = uint64_t(1) << i;
                if (assigned & bit)
                    continue;
                uint64_t adjacent = neighbors[i] & assigned;
                int completed = (neighbors[i] & ~assigned) == bit;
                for (uint64_t scan = adjacent; scan; scan &= scan - 1)
                    if ((neighbors[__builtin_ctzll(scan)] & ~assigned) == bit)
                        ++completed;
                const auto rank =
                    std::make_tuple(completed, __builtin_popcountll(adjacent),
                                    -__builtin_popcountll(neighbors[i] & ~assigned), quads[i].score);
                if (rank > best_rank) {
                    best_rank = rank;
                    best = i;
                }
            }
            ordered.push_back(quads.at(best));
            assigned |= uint64_t(1) << best;
        }
        quads = std::move(ordered);
    }

    void make_collars(int n) {
        const int nq = static_cast<int>(quads.size());
        orientations.resize(nq);
        affected.resize(nq);
        std::vector<int> slots(faces.size(), -1);
        for (int k = 0; k < nq; ++k)
            slots[quads[k].face] = k;
        std::vector<int> darts(n * n, -1);
        for (size_t f = 0; f < faces.size(); ++f) {
            const Ring &vs = faces[f];
            for (size_t j = 0; j < vs.size(); ++j)
                darts[vs[j] * n + vs[(j + 1) % vs.size()]] = int(f) * 8 + int(j);
        }
        const auto &table = az345_rings::domains();
        for (int k = 0; k < nq; ++k) {
            const auto &q = quads[k];
            for (int previous = 0; previous <= k; ++previous)
                if (q.mask & quads[previous].mask)
                    affected[k].push_back(previous);
            std::array<Ring, 4> fans;
            for (int j = 0; j < 4; ++j) {
                int v = q.v[j], arr = q.v[(j + 3) % 4], dep = q.v[(j + 1) % 4];
                while (arr != dep) {
                    int dart = darts.at(v * n + arr);
                    if (dart < 0 || fans[j].size() >= 4)
                        throw std::logic_error("invalid vertex fan");
                    fans[j].push_back(dart);
                    const auto &cycle = faces[dart / 8];
                    arr = cycle[(dart % 8 + cycle.size() - 1) % cycle.size()];
                }
            }
            // The chosen rotation starts at the two obtuse corners of Z.
            for (int shift = 0; shift < 4; ++shift) {
                az345_rings::Degrees degrees;
                for (int j = 0; j < 4; ++j)
                    degrees[j] = 1 + int(fans[(shift + j) % 4].size());
                const auto &domain = table[az345_rings::degree_key(degrees)];
                auto &query = orientations[k][shift];
                query.blocks = (domain.count + 63) / 64;
                query.fixed = domain.all;
                if (!query.blocks)
                    continue;
                for (int j = 0; j < 4; ++j) {
                    const auto &fan = fans[(shift + j) % 4];
                    for (size_t s = 0; s < fan.size(); ++s) {
                        int f = fan[s] / 8, slot = slots[f];
                        const auto &support = domain.support[j][s];
                        if (slot >= 0)
                            query.variable.push_back({slot, fan[s] % 8, &support});
                        else
                            for (int b = 0; b < query.blocks; ++b)
                                query.fixed[b] &= support[faces[f].size() - 3][b];
                    }
                }
                std::sort(
                    query.variable.begin(), query.variable.end(),
                    [](const VariableSector &a, const VariableSector &b) { return a.slot < b.slot; });
            }
        }
    }

    bool angular_prefix(int depth) const {
        // quad label order in words[]; -1 denotes a rectangle or a parallelogram.
        static constexpr int shift[7] = {2, -1, 1, -1, 3, -1, 0};
        for (int k : affected[depth]) {
            int s = shift[colors[k]];
            if (s >= 0 && !orientations[k][s].admits(colors, depth + 1))
                return false;
        }
        return true;
    }

    void make_actions(int group_size, const unsigned char *maps, int stride) {
        if (group_size == 1 || quads.empty())
            return;
        std::set<Action> unique;
        for (int g = 1; g < group_size; ++g) {
            const auto *perm = maps + g * stride;
            Action action(quads.size());
            bool identity = true;
            for (size_t i = 0; i < quads.size(); ++i) {
                Word mapped;
                uint64_t mask = 0;
                for (int j = 0; j < 4; ++j) {
                    mapped[j] = perm[quads[i].v[j]];
                    mask |= uint64_t(1) << mapped[j];
                }
                auto target = std::find_if(quads.begin(), quads.end(),
                                           [&](const Quad &q) { return q.mask == mask; });
                if (target == quads.end())
                    throw std::logic_error("Invalid plantri symmetry");
                size_t j = target - quads.begin();
                auto &t = action[j];
                t[0] = int(i);
                if (j != i)
                    identity = false;
                Word order;
                for (int k = 0; k < 4; ++k)
                    order[k] =
                        int(std::find(mapped.begin(), mapped.end(), target->v[k]) - mapped.begin());
                for (int l = 0; l < 7; ++l) {
                    Word image;
                    for (int k = 0; k < 4; ++k)
                        image[k] = words[l][order[k]];
                    int m = int(std::find(words.begin(), words.end(), image) - words.begin());
                    if (m == 7)
                        throw std::logic_error("Invalid quadrangle word image");
                    t[1 + l] = m;
                    if (m != l)
                        identity = false;
                }
            }
            if (!identity)
                unique.insert(std::move(action));
        }
        actions.assign(unique.begin(), unique.end());
    }
    bool canonical_prefix(int size) const {
        for (const auto &action : actions) {
            for (int j = 0; j < size; ++j) {
                const Transform &t = action[j];
                if (t[0] >= size)
                    break;
                int other = t[1 + colors[t[0]]];
                if (colors[j] > other)
                    return false;
                if (colors[j] < other)
                    break;
            }
        }
        return true;
    }
    void emit(int mask) {
        produced = true;
        candidates.increment();
        families[mask].increment();
#ifndef AZ345_FILTER
        if (!samples_left)
            return;
#endif
        for (size_t i = 0; i < quads.size(); ++i) {
            const auto &word = words[colors[i]];
            std::copy(word.begin(), word.end(), corner_words[quads[i].face].begin());
        }
#ifdef AZ345_FILTER
        az345_filter_map(faces, corner_words);
#endif
        if (samples_left) {
            --samples_left;
            for (size_t i = 0; i < faces.size(); ++i) {
                if (i)
                    std::cout << ' ';
                for (size_t k = 0; k < faces[i].size(); ++k) {
                    if (k)
                        std::cout << ',';
                    std::cout << faces[i][k] << '/' << corner_words[i][k];
                }
            }
            std::cout << '\n';
        }
    }
    void visit(int depth, int mask) {
        nodes.increment();
        if (depth == int(quads.size())) {
            emit(mask);
            return;
        }
        const auto &v = quads[depth].v;
        for (int i = 0; i < 7; ++i) {
            const auto &w = words[i];
            bool fit = true;
            for (int j = 0; j < 4; ++j)
                if (totals[v[j]] + angle[w[j]] - 60 >= 360) {
                    fit = false;
                    break;
                }
            if (!fit)
                continue;
            colors[depth] = i;
            if (!canonical_prefix(depth + 1))
                continue;
            if (prune_z && !angular_prefix(depth)) {
                z_pruned.increment();
                if (depth + 1 < int(quads.size()))
                    z_pruned_early.increment();
                continue;
            }
            if (prune_hinges && !hinge_prefix(depth+1)) continue;
            for (int j = 0; j < 4; ++j)
                totals[v[j]] += angle[w[j]] - 60;
            int wordmask = w[0] != w[2] ? 2 : (w[0] != w[1] ? 1 : 0);
            visit(depth + 1, mask | wordmask);
            for (int j = 0; j < 4; ++j)
                totals[v[j]] -= angle[w[j]] - 60;
        }
    }

  public:
    void enumerate(int n, int nf, const unsigned char *sizes, const unsigned char *cycles,
                   int group_size, const unsigned char *perms, int stride) {
        totals.assign(n, 0);
        for (int f = 0; f < nf; ++f) {
            int m = sizes[f];
            faces.emplace_back(cycles, cycles + m);
            corner_words.emplace_back(m, m);
            for (int k = 0; k < m; ++k)
                totals[cycles[k]] += (m == 4 ? 60 : angle[m]);
            if (m == 4) {
                Quad q;
                q.face = f;
                for (int k = 0; k < 4; ++k) {
                    q.v[k] = cycles[k];
                    q.mask |= uint64_t(1) << cycles[k];
                }
                quads.push_back(q);
            }
            cycles += m;
        }
        if (*std::max_element(totals.begin(), totals.end()) >= 360)
            return;
        for (auto &q : quads)
            for (int v : q.v)
                q.score += totals[v];
        order_quads();
        colors.assign(quads.size(), 0);
        if (prune_hinges) {
            Ring slots(faces.size(), -1);
            for (size_t i=0; i<quads.size(); ++i) slots[quads[i].face] = int(i);
            hinge_tests.build(faces, n, slots, int(quads.size()));
            if (!hinge_prefix(0)) return;
        }
        make_actions(group_size, perms, stride);
        if (prune_z && !quads.empty())
            make_collars(n);
        visit(0, 0);
        if (produced)
            productive.increment();
    }
};
} // namespace

extern "C" void az345_host(int n, int nf, const unsigned char *sizes, const unsigned char *cycles,
                           int group_size, const unsigned char *permutations, int stride) {
    hosts.increment();
    Decoration().enumerate(n, nf, sizes, cycles, group_size, permutations, stride);
}

extern "C" void az345_summary(int n, int residue, int modulus) {
    auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cerr << "AZ345 vertices=" << n << " residue=" << residue << " modulus=" << modulus
              << " hosts=" << hosts.str() << " productive=" << productive.str()
              << " accepted=" << candidates.str() << " constant=" << families[0].str()
              << " A=" << families[1].str() << " Z=" << families[2].str() << " AZ=" << families[3].str()
              << " nodes=" << nodes.str() << " z_pruned=" << z_pruned.str()
              << " z_pruned_early=" << z_pruned_early.str() << " z_pruning=" << int(prune_z);
    if (prune_hinges)
        std::cerr << " hinge_pruned=" << hinge_pruned.str()
                  << " hinge_pruned_early=" << hinge_pruned_early.str();
    if (!prune_z)
        std::cerr << " raw=" << candidates.str();
    std::cerr << " seconds=" << elapsed << '\n';
#ifdef AZ345_FILTER
    az345_filter_summary(std::cerr);
#endif
}
