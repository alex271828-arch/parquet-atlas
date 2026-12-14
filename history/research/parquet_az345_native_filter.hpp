// Fixed-metric filters for closed AZ345 maps. Checked field arithmetic and all
// deciding predicates are exact. A resource limit explicitly defers a map.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace az345_metric {
using Wide = __int128;
struct Limit {};

// (p+q*phi)/d, phi^2=phi+1. 59 bits per normalized component leaves
// room for every temporary below in signed 128-bit arithmetic.
struct Q {
    int64_t p = 0, q = 0, d = 1;
    Q() = default;
    Q(int64_t v) : p(v) {}
    static Wide absval(Wide a) { return a < 0 ? -a : a; }
    static Wide gcd(Wide a, Wide b) {
        while (b) {
            Wide t = a % b;
            a = b;
            b = t;
        }
        return a;
    }
    static Q make(Wide a, Wide b, Wide c) {
        if (c == 0)
            throw std::logic_error("zero field denominator");
        if (c < 0) {
            a = -a;
            b = -b;
            c = -c;
        }
        if (c != 1) {
            Wide common = gcd(gcd(c, absval(a)), absval(b));
            a /= common;
            b /= common;
            c /= common;
        }
        constexpr int64_t bound = INT64_C(1) << 59;
        if (absval(a) >= bound || absval(b) >= bound || c >= bound)
            throw Limit{};
        Q result;
        result.p = a;
        result.q = b;
        result.d = c;
        return result;
    }
    bool zero() const { return p == 0 && q == 0; }
    int sign() const {
        if (!q)
            return (p > 0) - (p < 0);
        Wide a = 2 * Wide(p) + q;
        if (a == 0 || (a > 0) == (q > 0))
            return q > 0 ? 1 : -1;
        return a * a > 5 * Wide(q) * q ? (a > 0 ? 1 : -1) : (q > 0 ? 1 : -1);
    }
    Q neg() const {
        Q a = *this;
        a.p = -p;
        a.q = -q;
        return a;
    }
    bool operator==(Q b) const { return p == b.p && q == b.q && d == b.d; }
    bool operator!=(Q b) const { return !(*this == b); }
    Q operator+(Q b) const {
        if (zero())
            return b;
        if (b.zero())
            return *this;
        if (d == b.d)
            return make(Wide(p) + b.p, Wide(q) + b.q, d);
        return make(Wide(p) * b.d + Wide(b.p) * d, Wide(q) * b.d + Wide(b.q) * d, Wide(d) * b.d);
    }
    Q operator-(Q b) const { return *this + b.neg(); }
    Q operator*(Q b) const {
        if (zero() || b.zero())
            return Q();
        Wide w = Wide(q) * b.q;
        return make(Wide(p) * b.p + w, Wide(p) * b.q + Wide(q) * b.p + w, Wide(d) * b.d);
    }
    Q operator/(Q b) const {
        if (b.zero())
            throw std::logic_error("zero field divisor");
        if (zero())
            return Q();
        if (*this == b)
            return Q(1);
        if (!b.q)
            return *this * make(b.d, 0, b.p);
        Wide norm = Wide(b.p) * b.p + Wide(b.p) * b.q - Wide(b.q) * b.q;
        return *this * make(Wide(b.d) * (b.p + b.q), -Wide(b.d) * b.q, norm);
    }
};

using FaceList = std::vector<std::vector<int>>;
using Vec = std::vector<Q>;
using Matrix = std::vector<Vec>;
enum class Verdict { reject_length, reject_gram, advance, deferred };

inline bool enabled(const char *name) {
    const char *value = std::getenv(name);
    return value && std::string(value) == "1";
}
inline int pair_id(int a, int b, int n) {
    return a < b ? a * n + b : b * n + a;
}
struct Classes {
    std::vector<int> parent;
    explicit Classes(int n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
    int root(int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void join(int a, int b) {
        a = root(a);
        b = root(b);
        parent[a] = b;
    }
};

// A phase-I simplex over the ordered field. Solve Hx>=1 with x>=0.
// This is equivalent by homogeneity to strict positivity of all length forms.
// Bland's rule handles degeneracy; the iteration cap never rejects a map.
inline bool positive_point(const Matrix &H, Vec &point) {
    const int n = point.size(), m = H.size(), rhs = n + 1;
    Matrix t(m + 1, Vec(n + 2));
    std::vector<int> basic(m), nonbasic(n + 1);
    std::iota(basic.begin(), basic.end(), n);
    std::iota(nonbasic.begin(), nonbasic.end(), 0);
    nonbasic[n] = n + m;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j)
            t[i][j] = H[i][j].neg();
        t[i][n] = -1;
        t[i][rhs] = -1;
    }
    t[m][n] = 1;
    auto pivot = [&](int r, int s) {
        Q inv = Q(1) / t[r][s];
        for (int j = 0; j <= rhs; ++j)
            if (j != s)
                t[r][j] = t[r][j] * inv;
        for (int i = 0; i <= m; ++i)
            if (i != r && !t[i][s].zero()) {
                Q a = t[i][s];
                for (int j = 0; j <= rhs; ++j)
                    if (j != s && !t[r][j].zero())
                        t[i][j] = t[i][j] - a * t[r][j];
                t[i][s] = (a * inv).neg();
            }
        t[r][s] = inv;
        std::swap(basic[r], nonbasic[s]);
    };
    pivot(0, n);
    for (int steps = 0; steps < 2000; ++steps) {
        int s = -1;
        for (int j = 0; j <= n; ++j)
            if (t[m][j].sign() < 0 && (s < 0 || nonbasic[j] < nonbasic[s]))
                s = j;
        if (s < 0) {
            if (t[m][rhs].sign() < 0) {
                // Reduced costs of the original slacks give a Farkas witness:
                // y >= 0, sum(y) > 0 and H^T y <= 0 are incompatible with
                // x >= 0 and Hx >= 1. Verify the witness before rejecting.
                Vec combination(n);
                Q mass;
                for (int j = 0; j <= n; ++j) {
                    int i = nonbasic[j] - n;
                    if (i < 0 || i >= m)
                        continue;
                    Q y = t[m][j];
                    if (y.sign() < 0)
                        throw std::logic_error("negative phase-I dual weight");
                    if (y.zero())
                        continue;
                    mass = mass + y;
                    for (int k = 0; k < n; ++k)
                        combination[k] = combination[k] + y * H[i][k];
                }
                if (mass.sign() <= 0 ||
                    std::any_of(combination.begin(), combination.end(), [](Q a) { return a.sign() > 0; }))
                    throw std::logic_error("unverified phase-I infeasibility certificate");
                return false;
            }
            if (!t[m][rhs].zero())
                throw std::logic_error("unexpected phase-I optimum");
            point.assign(n, Q());
            for (int i = 0; i < m; ++i)
                if (basic[i] < n)
                    point[basic[i]] = t[i][rhs];
            return true;
        }
        int r = -1;
        Q best;
        for (int i = 0; i < m; ++i)
            if (t[i][s].sign() > 0) {
                Q a = t[i][rhs] / t[i][s];
                if (r < 0 || (a - best).sign() < 0 || (a == best && basic[i] < basic[r])) {
                    r = i;
                    best = a;
                }
            }
        if (r < 0)
            throw std::logic_error("unbounded phase-I objective");
        pivot(r, s);
    }
    throw Limit{};
}

inline bool solve_lengths(const FaceList &v, const FaceList &w, int n, Vec &lengths,
                          std::vector<int> *edge_blocks = nullptr) {
    std::vector<int> index(n * n, -1), codes;
    FaceList cycle(v.size());
    for (size_t f = 0; f < v.size(); ++f)
        for (size_t j = 0; j < v[f].size(); ++j) {
            int k = pair_id(v[f][j], v[f][(j + 1) % v[f].size()], n);
            if (index[k] < 0) {
                index[k] = codes.size();
                codes.push_back(k);
            }
            cycle[f].push_back(index[k]);
        }
    Classes ds(codes.size());
    std::vector<int> z_start(v.size(), -1);
    for (size_t f = 0; f < v.size(); ++f) {
        const auto &e = cycle[f];
        if (e.size() == 3) {
            ds.join(e[0], e[1]);
            ds.join(e[1], e[2]);
        }
        if (e.size() != 4)
            continue;
        if (w[f][0] == w[f][2]) {
            ds.join(e[0], e[2]);
            ds.join(e[1], e[3]);
        } else {
            int j = 0;
            while (!(w[f][j] == 3 && w[f][(j + 1) % 4] == 3))
                ++j;
            ds.join(e[(j + 1) % 4], e[(j + 3) % 4]);
            z_start[f] = j;
        }
    }
    std::vector<int> reduced(codes.size(), -1), cls(codes.size());
    int variables = 0;
    for (size_t i = 0; i < codes.size(); ++i) {
        int r = ds.root(i);
        if (reduced[r] < 0)
            reduced[r] = variables++;
        cls[i] = reduced[r];
    }
    for (auto &e : cycle)
        for (int &x : e)
            x = cls[x];
    Matrix a;
    // In the oblique basis of successive pentagon directions e0,e1,
    // e(k+2) = (phi-1)e(k+1)-e(k). These are their two coordinate rows.
    const Q tau = Q::make(-1, 1, 1);
    const std::array<Q, 5> px{1, 0, -1, tau.neg(), tau}, py{0, 1, tau, tau.neg(), -1};
    for (size_t f = 0; f < v.size(); ++f) {
        const auto &e = cycle[f];
        if (z_start[f] >= 0) {
            int j = z_start[f];
            Vec row(variables);
            row[e[j]] = row[e[j]] + 1;
            row[e[(j + 2) % 4]] = row[e[(j + 2) % 4]] - 1;
            row[e[(j + 1) % 4]] = row[e[(j + 1) % 4]] - 1;
            a.push_back(std::move(row));
        } else if (e.size() == 5) {
            for (const auto *coeff : {&px, &py}) {
                Vec row(variables);
                for (int i = 0; i < 5; ++i)
                    row[e[i]] = row[e[i]] + (*coeff)[i];
                a.push_back(std::move(row));
            }
        }
    }
    std::vector<int> piv, free;
    for (int j = 0; j < variables; ++j) {
        const int r = piv.size();
        int i = r;
        while (i < int(a.size()) && a[i][j].zero())
            ++i;
        if (i == int(a.size())) {
            free.push_back(j);
            continue;
        }
        if (i != r)
            std::swap(a[i], a[r]);
        Q divisor = a[r][j];
        for (int k = j; k < variables; ++k)
            a[r][k] = a[r][k] / divisor;
        for (int l = 0; l < int(a.size()); ++l)
            if (l != r && !a[l][j].zero()) {
                Q factor = a[l][j];
                for (int k = j; k < variables; ++k)
                    if (!a[r][k].zero())
                        a[l][k] = a[l][k] - factor * a[r][k];
            }
        piv.push_back(j);
    }
    if (free.empty())
        return false;
    Matrix forms(variables, Vec(free.size()));
    for (size_t i = 0; i < free.size(); ++i)
        forms[free[i]][i] = 1;
    for (size_t i = 0; i < piv.size(); ++i)
        for (size_t j = 0; j < free.size(); ++j)
            forms[piv[i]][j] = a[i][free[j]].neg();
    Vec point(free.size(), Q(1));
    bool feasible_ones = true;
    for (const auto &row : forms) {
        bool has_plus = false;
        Q total;
        for (Q x : row) {
            has_plus |= x.sign() > 0;
            total = total + x;
        }
        if (!has_plus)
            return false;
        feasible_ones &= total.sign() > 0;
    }
    if (!feasible_ones && !positive_point(forms, point))
        return false;
    Vec values;
    for (const auto &row : forms) {
        Q x;
        for (size_t i = 0; i < row.size(); ++i)
            if (!row[i].zero())
                x = x + row[i] * point[i];
        if (x.sign() <= 0)
            throw std::logic_error("unverified length point");
        values.push_back(x);
    }
    lengths.assign(n * n, Q());
    for (size_t i = 0; i < codes.size(); ++i)
        lengths[codes[i]] = values[cls[i]];
    if (edge_blocks) {
        // Each nullspace row represents an edge length as a linear form in
        // free coordinates. Two rows have the same normalized coefficients
        // exactly when their length ratio is constant on the whole kernel.
        using Key = std::vector<std::array<int64_t, 4>>;
        std::map<Key, int> blocks;
        std::vector<int> block_of_class;
        for (const auto &form : forms) {
            Key key;
            Q leading;
            for (size_t j = 0; j < form.size(); ++j) {
                if (form[j].zero())
                    continue;
                if (key.empty())
                    leading = form[j];
                Q coefficient = form[j] / leading;
                key.push_back({static_cast<int64_t>(j), coefficient.p, coefficient.q, coefficient.d});
            }
            auto it = blocks.emplace(std::move(key), static_cast<int>(blocks.size())).first;
            block_of_class.push_back(it->second);
        }
        edge_blocks->assign(n * n, -1);
        for (size_t i = 0; i < codes.size(); ++i)
            (*edge_blocks)[codes[i]] = block_of_class[cls[i]];
    }
    return true;
}

using Sparse = std::map<int, Q>;
inline void add(Sparse &row, int col, Q x) {
    if (x.zero())
        return;
    auto found = row.find(col);
    if (found == row.end()) {
        row.emplace(col, x);
        return;
    }
    found->second = found->second + x;
    if (found->second.zero())
        row.erase(found);
}
struct Relation {
    std::array<int, 4> v;
    std::array<Q, 4> coeff;
    Q rhs;
};

inline bool affine_distances(const FaceList &faces, const FaceList &words, int n, const Vec &lengths,
                             Vec &dist, std::vector<bool> &known) {
    for (int k = 0; k < n * n; ++k)
        if (!lengths[k].zero()) {
            known[k] = true;
            dist[k] = lengths[k] * lengths[k];
        }
    std::array<Q, 7> cos2{};
    cos2[3] = 1;
    cos2[5] = Q::make(1, -1, 1);
    cos2[6] = -1;
    for (size_t f = 0; f < faces.size(); ++f) {
        const auto &v = faces[f];
        int m = v.size();
        for (int i = 0; i < m; ++i) {
            int a = v[(i + m - 1) % m], b = v[i], c = v[(i + 1) % m];
            Q u = lengths[pair_id(a, b, n)], t = lengths[pair_id(b, c, n)];
            Q square = u * u + t * t - cos2[words[f][i]] * u * t;
            int k = pair_id(a, c, n);
            if (known[k] && dist[k] != square)
                return false;
            known[k] = true;
            dist[k] = square;
        }
    }
    std::vector<Relation> relations;
    // x=(1-t-s)a+tb+sc within a face. For any vertex y this gives a
    // linear identity between the four squared distances to y, including
    // the constant t*|b-a|²+s*|c-a|²-|x-a|².
    for (const auto &v : faces) {
        if (v.size() == 3)
            continue;
        int a = v[0], b = v[1], c = v[2];
        Q U = dist[pair_id(a, b, n)], V = dist[pair_id(a, c, n)];
        Q W = (U + V - dist[pair_id(b, c, n)]) / 2, det = U * V - W * W;
        if (det.sign() <= 0)
            throw std::logic_error("degenerate fixed face");
        for (size_t i = 3; i < v.size(); ++i) {
            int x = v[i];
            Q X = dist[pair_id(a, x, n)];
            Q B = (U + X - dist[pair_id(b, x, n)]) / 2, C = (V + X - dist[pair_id(c, x, n)]) / 2;
            Q t = (V * B - W * C) / det, s = (U * C - W * B) / det;
            relations.push_back({{a, b, c, x}, {Q(1) - t - s, t, s, -1}, t * U + s * V - X});
        }
    }
    std::map<int, std::pair<Sparse, Q>> piv;
    for (const auto &eq : relations)
        for (int y = 0; y < n; ++y) {
            Q rhs = eq.rhs;
            Sparse row;
            for (int i = 0; i < 4; ++i)
                if (y != eq.v[i]) {
                    int k = pair_id(y, eq.v[i], n);
                    if (known[k])
                        rhs = rhs - eq.coeff[i] * dist[k];
                    else
                        add(row, k, eq.coeff[i]);
                }
            while (!row.empty()) {
                auto ix = row.begin();
                int k = ix->first;
                Q factor = ix->second;
                row.erase(ix);
                auto found = piv.find(k);
                if (found == piv.end()) {
                    for (auto &term : row)
                        term.second = term.second / factor;
                    piv.emplace(k, std::make_pair(std::move(row), rhs / factor));
                    rhs = 0;
                    break;
                }
                const auto &previous = found->second;
                rhs = rhs - factor * previous.second;
                for (auto &term : previous.first)
                    add(row, term.first, (factor * term.second).neg());
            }
            if (!rhs.zero())
                return false;
        }
    // Back-substitute all free terms: individually unforced terms can cancel.
    for (auto it = piv.rbegin(); it != piv.rend(); ++it) {
        Sparse free;
        Q value = it->second.second;
        for (const auto &term : it->second.first) {
            auto found = piv.find(term.first);
            Q c = term.second;
            if (found == piv.end())
                add(free, term.first, c.neg());
            else {
                value = value - c * found->second.second;
                for (auto &v : found->second.first)
                    add(free, v.first, (c * v.second).neg());
            }
        }
        it->second = {std::move(free), value};
        if (it->second.first.empty()) {
            known[it->first] = true;
            dist[it->first] = value;
        }
    }
    return true;
}

// Orthogonally project known vertices onto an actual face plane. Off-face
// vertices have positive signed heights on the same side. Their products
// must agree with the residual dot products, since the normal has rank one.
inline bool support_gram(const FaceList &faces, int n, const Vec &d, const std::vector<bool> &known) {
    for (int k = 0; k < n * n; ++k)
        if (known[k] && d[k].sign() <= 0)
            return false;
    struct Projected {
        int vertex;
        Q X, B, C, height;
    };
    for (const auto &v : faces) {
        int a = v[0], b = v[1], c = v[2];
        Q U = d[pair_id(a, b, n)], V = d[pair_id(a, c, n)];
        Q W = (U + V - d[pair_id(b, c, n)]) / 2, det = U * V - W * W;
        std::vector<Projected> projected;
        for (int x = 0; x < n; ++x) {
            if (std::find(v.begin(), v.end(), x) != v.end())
                continue;
            int ax = pair_id(a, x, n), bx = pair_id(b, x, n), cx = pair_id(c, x, n);
            if (!known[ax] || !known[bx] || !known[cx])
                continue;
            Q X = d[ax], B = (U + X - d[bx]) / 2, C = (V + X - d[cx]) / 2;
            Q s = V * B - W * C, t = U * C - W * B, height = det * X - s * B - t * C;
            if (height.sign() <= 0)
                return false;
            for (const auto &y : projected) {
                int xy = pair_id(x, y.vertex, n);
                if (!known[xy])
                    continue;
                Q prod = det * (X + y.X - d[xy]) / 2 - s * y.B - t * y.C;
                if (prod.sign() <= 0 || prod * prod != height * y.height)
                    return false;
            }
            projected.push_back({x, X, B, C, height});
        }
    }
    return true;
}

// For a partial disk we have no right to fix its entire metric. Within each
// proportionality block every possible continuation has these same edge lengths
// up to a common scale, so that block's affine and Gram tests are necessary.
inline Verdict partial_lengths_gram(const FaceList &faces, const FaceList &words, int n) {
    if (faces.empty())
        return Verdict::advance;
    try {
        Vec lengths;
        std::vector<int> edge_blocks;
        if (!solve_lengths(faces, words, n, lengths, &edge_blocks))
            return Verdict::reject_length;
        int count = *std::max_element(edge_blocks.begin(), edge_blocks.end()) + 1;
        FaceList members(count), supported(count);
        for (int k = 0; k < n * n; ++k)
            if (edge_blocks[k] >= 0)
                members[edge_blocks[k]].push_back(k);
        for (size_t f = 0; f < faces.size(); ++f) {
            const auto &v = faces[f];
            int block = edge_blocks[pair_id(v.back(), v.front(), n)];
            bool complete = true;
            for (size_t j = 1; j < v.size(); ++j)
                if (edge_blocks[pair_id(v[j - 1], v[j], n)] != block) {
                    complete = false;
                    break;
                }
            if (complete)
                supported[block].push_back(f);
        }
        for (int block = 0; block < count; ++block) {
            const auto &fs = supported[block];
            if (fs.empty() || (fs.size() == 1 && members[block].size() == faces[fs[0]].size()))
                continue;
            FaceList whole_faces, whole_words;
            for (int f : fs) {
                whole_faces.push_back(faces[f]);
                whole_words.push_back(words[f]);
            }
            Vec block_lengths(n * n), squared(n * n);
            std::vector<bool> known(n * n, false);
            for (int k : members[block])
                block_lengths[k] = lengths[k];
            if (!affine_distances(whole_faces, whole_words, n, block_lengths, squared, known) ||
                !support_gram(whole_faces, n, squared, known))
                return Verdict::reject_gram;
        }
        return Verdict::advance;
    } catch (const Limit &) {
        return Verdict::deferred;
    }
}

inline Verdict evaluate(const FaceList &faces, const FaceList &words) {
    // Biedl--Lubiw--Spriggs, Theorem 3: a closed angle map admitting any
    // convex realization admits the particular positive closure metric
    // selected here. Therefore its Gram obstructions reject the whole map.
    int n = 0;
    for (const auto &v : faces)
        for (int i : v)
            n = std::max(n, i + 1);
    try {
        Vec lengths;
        if (!solve_lengths(faces, words, n, lengths))
            return Verdict::reject_length;
        Vec squared(n * n);
        std::vector<bool> known(n * n, false);
        if (!affine_distances(faces, words, n, lengths, squared, known) ||
            !support_gram(faces, n, squared, known))
            return Verdict::reject_gram;
        return Verdict::advance;
    } catch (const Limit &) {
        return Verdict::deferred;
    }
}
inline const char *name(Verdict v) {
    constexpr const char *names[] = {"reject_length", "reject_gram", "advance", "deferred"};
    return names[static_cast<int>(v)];
}
inline std::array<Wide, 4> &counts() {
    static std::array<Wide, 4> values{};
    return values;
}
inline std::string decimal(Wide x) {
    std::string s;
    do {
        s.push_back(char('0' + int(x % 10)));
        x /= 10;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}
} // namespace az345_metric

inline void az345_filter_map(const az345_metric::FaceList &faces, const az345_metric::FaceList &words) {
    using namespace az345_metric;
    Verdict result = evaluate(faces, words);
    auto &counter = counts()[static_cast<int>(result)];
    if (counter == (Wide(1) << 126))
        throw std::overflow_error("AZ345 filter count exceeds supported range");
    ++counter;
    static const bool keep = enabled("AZ345_KEEP"), audit = enabled("AZ345_FILTER_QA");
    if (!audit && !(keep && (result == Verdict::advance || result == Verdict::deferred)))
        return;
    std::cout << name(result);
    for (size_t f = 0; f < faces.size(); ++f) {
        std::cout << ' ';
        for (size_t j = 0; j < faces[f].size(); ++j) {
            if (j)
                std::cout << ',';
            std::cout << faces[f][j] << '/' << words[f][j];
        }
    }
    std::cout << '\n';
}
inline void az345_filter_summary(std::ostream &out) {
    using namespace az345_metric;
    out << "AZ345_FILTER";
    for (int i = 0; i < 4; ++i)
        out << " " << az345_metric::name(static_cast<az345_metric::Verdict>(i)) << '='
            << az345_metric::decimal(az345_metric::counts()[i]);
    out << '\n';
    if (enabled("AZ345_KEEP") && enabled("AZ345_STREAM_TRAILER") && !enabled("AZ345_FILTER_QA")) {
        std::cout << "AZ345_END";
        for (auto verdict : {Verdict::advance, Verdict::deferred})
            std::cout << ' ' << name(verdict) << '=' << decimal(counts()[static_cast<int>(verdict)]);
        std::cout << '\n';
    }
}
