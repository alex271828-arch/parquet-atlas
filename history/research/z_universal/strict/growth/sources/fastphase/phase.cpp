// Integer phase I, with the same entering variable and ratio test as
// openings/lengths.py.  Produce a witness only.  Python checks it exactly.
#include <algorithm>
#include <limits>
#include <numeric>
#include <vector>

namespace {
using Int = long long;
using Wide = __int128;
static_assert(std::numeric_limits<Int>::digits == 63);

// Every stored coefficient has magnitude <= B.  A difference of two
// products then fits in Wide.  A large result requests arbitrary precision.
constexpr Int B = Int(1) << 60;
struct Retry {};
Int store(Wide x) {
    if (x < -B || x > B) throw Retry{};
    return Int(x);
}

void primitive(Int *row, int k) {
    Int g = 0;
    for (int i = 0; i < k && g != 1; ++i)
        g = std::gcd(g, row[i]);
    if (g > 1)
        for (int i = 0; i < k; ++i)
            row[i] /= g;
}

void eliminate(Int *row, const Int *pivot, int j, int k) {
    Int a = pivot[j], b = row[j];
    if (!b) return;
    for (int i = 0; i < k; ++i)
        row[i] = store(Wide(a)*row[i] - Wide(b)*pivot[i]);
    primitive(row, k);
}

int phase(int n, int m, const Int *columns, Int *out) {
    int k = n + m + 2;
    std::vector<Int> data((m + 1)*k);
    std::vector<int> sign(m), basis(m);
    auto row = [&](int i) { return data.data() + i*k; };
    Int *goal = row(m);
    goal[k-2] = 1;
    for (int i = 0; i < m; ++i) {
        Int *r = row(i);
        Wide sum = 0;
        for (int j = 0; j < n; ++j)
            sum += columns[j*m+i];
        int s = sign[i] = sum > 0 ? -1 : 1;
        r[k-1] = store(-s*sum);
        goal[k-1] = store(goal[k-1] + r[k-1]);
        for (int j = 0; j < n; ++j) {
            r[j] = store(Wide(s)*columns[j*m+i]);
            goal[j] = store(goal[j] + r[j]);
        }
        basis[i] = n+i;
        r[n+i] = 1;
    }
    while (goal[k-1]) {
        int j = 0;
        while (j < n+m && goal[j] <= 0) ++j;
        if (j == n+m) {
            for (int i = 0; i < m; ++i)
                out[i] = store(-sign[i]*(goal[n+i]+goal[k-2]));
            primitive(out, m);
            return 0;
        }
        int p = -1;
        for (int i = 0; i < m; ++i) {
            if (row(i)[j] <= 0) continue;
            if (p < 0) { p = i; continue; }
            Wide lhs = Wide(row(i)[k-1])*row(p)[j];
            Wide rhs = Wide(row(p)[k-1])*row(i)[j];
            if (lhs < rhs || (lhs == rhs && basis[i] < basis[p])) p = i;
        }
        if (p < 0) throw Retry{};
        for (int i = 0; i <= m; ++i)
            if (i != p) eliminate(row(i), row(p), j, k);
        basis[p] = j;
    }
    Int scale = 1;
    for (int i = 0; i < m; ++i) {
        if (basis[i] >= n) continue;
        Int b = row(i)[basis[i]];
        if (b <= 0) throw Retry{};
        scale = store(Wide(scale/std::gcd(scale,b))*b);
    }
    std::fill_n(out, n, scale);
    for (int i = 0; i < m; ++i) {
        int j = basis[i];
        if (j < n)
            out[j] = store(scale + Wide(scale/row(i)[j])*row(i)[k-1]);
    }
    primitive(out, n);
    return 1;
}
} // namespace

extern "C" int phase_one(int n, int m, const Int *columns, Int *out) noexcept {
    if (n <= 0 || m <= 0 || n > 512 || m > 512) return -1;
    try {
        return phase(n, m, columns, out);
    } catch (...) {
        return -1;
    }
}
