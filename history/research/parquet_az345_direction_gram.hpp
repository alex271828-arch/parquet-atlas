// Exact, length-independent unit-direction obstructions on partial AZ345 maps.
#pragma once
#include "parquet_az345_native_filter.hpp"
#include <optional>

namespace az345_metric {
namespace direction_gram {
using Rows = std::map<int, Sparse>;

// A pivot row stands for x[pivot] + sum(row[k]*x[k]) = 0.
// The optional constant column stands for 1 and must never become a pivot.
class Echelon {
    Rows pivots;

    static void eliminate(Sparse &row, Q multiplier, const Sparse &terms) {
        for (const auto &[k, value] : terms)
            add(row, k, (multiplier * value).neg());
    }

  public:
    size_t rank() const { return pivots.size(); }

    bool insert(Sparse row, int constant = -1) {
        while (!row.empty()) {
            auto [j, value] = *row.begin();
            row.erase(row.begin());
            if (j == constant)
                return false;
            auto p = pivots.find(j);
            if (p == pivots.end()) {
                for (auto &term : row)
                    term.second = term.second / value;
                pivots.emplace(j, std::move(row));
                return true;
            }
            eliminate(row, value, p->second);
        }
        return true;
    }

    Sparse reduce(Sparse row) const {
        Sparse free;
        while (!row.empty()) {
            auto [j, value] = *row.begin();
            row.erase(row.begin());
            auto p = pivots.find(j);
            if (p == pivots.end())
                free.emplace(j, value);
            else
                eliminate(row, value, p->second);
        }
        return free;
    }
};

struct Dart {
    int edge, sign;
};

inline void face_relations(const std::vector<Dart> &cycle, const std::vector<int> &word, Echelon &eq) {
    const int m = static_cast<int>(word.size());
    auto relation = [&](std::initializer_list<std::pair<int, Q>> terms) {
        Sparse row;
        for (auto [j, value] : terms) {
            auto dart = cycle[j % m];
            add(row, dart.edge, value * Q(dart.sign));
        }
        eq.insert(std::move(row));
    };
    if (m == 3) {
        relation({{0, 1}, {1, 1}, {2, 1}});
    } else if (m == 5) {
        const Q tau = Q::make(-1, 1, 1);
        for (int j = 0; j < 3; ++j)
            relation({{j, 1}, {j + 1, tau.neg()}, {j + 2, 1}});
    } else if (word[0] == word[2]) {
        relation({{0, 1}, {2, 1}});
        relation({{1, 1}, {3, 1}});
    } else {
        // The base between the two 60-degree corners is the long base.
        int j = 0;
        while (word[j] != 3 || word[(j + 1) % m] != 3)
            ++j;
        relation({{j, 1}, {j + 2, 1}});
        relation({{j, 1}, {j + 1, 1}, {j + 3, 1}});
    }
}

inline Sparse product(const Sparse &a, const Sparse &b, int m) {
    Sparse row;
    for (auto [i, u] : a)
        for (auto [j, v] : b)
            add(row, pair_id(i, j, m), u * v);
    return row;
}

inline Verdict check(const FaceList &faces, const FaceList &words, int n) {
    if (faces.size() < 2)
        return Verdict::advance;
    std::vector<std::vector<Dart>> cycles;
    std::vector<int> edge_id(n * n, -1), multiplicity;
    FaceList incident(n);
    Echelon directions;
    for (size_t f = 0; f < faces.size(); ++f) {
        const auto &v = faces[f];
        std::vector<Dart> cycle;
        for (size_t j = 0; j < v.size(); ++j) {
            int a = v[j], b = v[(j + 1) % v.size()];
            int &id = edge_id[pair_id(a, b, n)];
            if (id < 0) {
                id = static_cast<int>(multiplicity.size());
                multiplicity.push_back(0);
                incident[a].push_back(id);
                incident[b].push_back(id);
            }
            cycle.push_back({id, a < b ? 1 : -1});
            ++multiplicity[id];
        }
        face_relations(cycle, words[f], directions);
        cycles.push_back(std::move(cycle));
    }

    const int m = static_cast<int>(multiplicity.size());
    const int dimension = m - static_cast<int>(directions.rank());
    if (dimension < 3 && *std::max_element(multiplicity.begin(), multiplicity.end()) > 1)
        return Verdict::reject_gram; // Distinct adjacent facets span all three dimensions.
    // The quadratic number of Gram entries limits this optional exploratory tier.
    if (dimension > 32)
        return Verdict::deferred;
    std::vector<Sparse> basis;
    for (int i = 0; i < m; ++i)
        basis.push_back(directions.reduce({{i, Q(1)}}));

    const int constant = m * m;
    Echelon gram;
    auto fix = [&](int a, int b, Q target) {
        Sparse row = product(basis[a], basis[b], m);
        add(row, constant, target.neg());
        return gram.insert(std::move(row), constant);
    };
    for (int i = 0; i < m; ++i)
        if (!fix(i, i, Q(1)))
            return Verdict::reject_gram;
    // Dot of consecutive darts is minus the cosine of the interior angle.
    const std::array<Q, 7> cosine{
        Q(), Q(), Q(), Q::make(1, 0, 2), Q(), Q::make(1, -1, 2), Q::make(-1, 0, 2)};
    for (size_t f = 0; f < cycles.size(); ++f) {
        const auto &cycle = cycles[f];
        for (size_t j = 0; j < cycle.size(); ++j) {
            Dart a = cycle[(j + cycle.size() - 1) % cycle.size()], b = cycle[j];
            if (!fix(a.edge, b.edge, Q(-a.sign * b.sign) * cosine[words[f][j]]))
                return Verdict::reject_gram;
        }
    }
    auto fixed_dot = [&](int a, int b) -> std::optional<Q> {
        Sparse residual = gram.reduce(product(basis[a], basis[b], m));
        if (residual.empty())
            return Q();
        if (residual.size() == 1 && residual.begin()->first == constant)
            return residual.begin()->second;
        return std::nullopt;
    };

    // A transverse section of the strictly convex tangent cone is a convex
    // polygon. Two of its vertex rays cannot be collinear, nor can three
    // lie in a common plane through the cone apex.
    for (const auto &edges : incident) {
        std::vector<std::vector<std::optional<Q>>> dots(edges.size(),
                                                        std::vector<std::optional<Q>>(edges.size()));
        for (size_t i = 0; i < edges.size(); ++i)
            for (size_t j = i + 1; j < edges.size(); ++j) {
                auto p = dots[i][j] = fixed_dot(edges[i], edges[j]);
                if (p && (Q(1) - *p * *p).sign() <= 0)
                    return Verdict::reject_gram;
                if (!p)
                    continue;
                for (size_t k = 0; k < i; ++k) {
                    auto q = dots[k][i], r = dots[k][j];
                    if (q && r && (Q(1) - *p * *p - *q * *q - *r * *r + Q(2) * *p * *q * *r).sign() <= 0)
                        return Verdict::reject_gram;
                }
            }
    }
    // If an extra ray at a facet vertex is formally in the facet's plane,
    // the plane fails strict support independently of the chosen Gram matrix.
    for (size_t f = 0; f < cycles.size(); ++f) {
        const auto &cycle = cycles[f];
        Echelon plane;
        plane.insert(basis[cycle[0].edge]);
        plane.insert(basis[cycle[1].edge]);
        for (int v : faces[f])
            for (int edge : incident[v]) {
                bool own =
                    std::any_of(cycle.begin(), cycle.end(), [&](Dart d) { return d.edge == edge; });
                if (!own && plane.reduce(basis[edge]).empty())
                    return Verdict::reject_gram;
            }
    }
    return Verdict::advance;
}
} // namespace direction_gram

inline Verdict partial_direction_gram(const FaceList &faces, const FaceList &words, int n) {
    try {
        return direction_gram::check(faces, words, n);
    } catch (const Limit &) {
        return Verdict::deferred;
    }
}
} // namespace az345_metric
