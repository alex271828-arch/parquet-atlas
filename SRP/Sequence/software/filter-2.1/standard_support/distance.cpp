// Exact fixed-width fast path for certificates.distance_bound.  Return zero
// on any unsupported input or overflow, leaving the decision to Python.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {
using Word = long long;  // Python array('q')
using Wide = __int128;
static_assert(sizeof(Word)==8 && sizeof(Wide)==16 && ~Wide(0)==-1);
constexpr Wide S = Wide(1)<<70, T = Wide(1)<<40;
constexpr Word limit = Word(1)<<52;

struct Interval {
    Wide lo=0, hi=0;
    bool add(Wide a, Wide b) {
        return !__builtin_add_overflow(lo,a,&lo) && !__builtin_add_overflow(hi,b,&hi);
    }
    bool shift(Wide d) { return add(d,d); }
};

// A signed quotient and a nonnegative remainder in base 2^60.
// |endpoint| < 2^75 and |weight| <= 2^52 ensure both products, and their
// negations, are representable. Sums and hop-weighted errors are checked.
bool endpoint(const Word *p, Wide &x) {
    constexpr Word base = Word(1)<<60;
    if (p[0]<=-32768 || p[0]>=32768 || p[1]<0 || p[1]>=base) return false;
    x=Wide(p[0])*base+p[1];
    return true;
}

bool run(int n, int u, int v, const Word *geometry, int size,
         const Word *weights, int chords, int rows, void *out) {
    if (n<1 || n>256 || u<0 || u>=v || v>n || !geometry || !weights || !out ||
        chords<1 || chords>65536 || rows<0 || rows>4096 ||
        size<n+6*chords || (size-n)%6) return false;
    for (int i=0;i<n;++i)
        if (geometry[i]<1 || geometry[i]>n) return false;
    for (int i=0;i<chords+rows*n;++i)
        if (weights[i]<-limit || weights[i]>limit) return false;

    // Store only the upper triangle. Each edge adds its two diagonal
    // entries and one off-diagonal entry, omitting the origin (label 0).
    std::vector<Interval> matrix(n*n);
    auto entry=[&](int i,int j)->Interval& {
        return matrix[std::min(i,j)*n+std::max(i,j)];
    };
    auto edge=[&](int p,int q,Wide d) {
        return (p==0 || entry(p-1,p-1).shift(d)) &&
               (q==0 || entry(q-1,q-1).shift(d)) &&
               (p==0 || q==0 || entry(p-1,q-1).shift(-d));
    };
    if (!edge(u,v,-S*T)) return false;
    Interval left;
    int k=0;
    for (int offset=n;offset<size;offset+=6,++k) {
        const Word *p=geometry+offset;
        Wide a,b;
        if (!endpoint(p+2,a) || !endpoint(p+4,b) || a>b) return false;
        if (k<chords) {
            if (p[0]<0 || p[0]>n || p[1]<0 || p[1]>n || p[0]==p[1]) return false;
            Word w=weights[k];
            if (w<0) std::swap(a,b);
            if (!left.add(a*w,b*w) || !edge(int(p[0]),int(p[1]),S*w)) return false;
        } else {
            if (p[0]<0 || p[0]>=rows || p[1]<0 || p[1]>=n) return false;
            int i=int(p[1]);
            const Word *row=weights+chords+p[0]*n;
            for (int j=0;j<n;++j) {
                Word w=row[j];
                if (!w) continue;
                Wide lo=-(w>0?b:a)*w, hi=-(w>0?a:b)*w;
                // Subtract A'Y and Y'A. Both terms hit the same diagonal.
                auto &cell=entry(i,j);
                if (!cell.add(lo,hi) || (i==j && !cell.add(lo,hi))) return false;
            }
        }
    }
    Wide error=0;
    for (int i=0;i<n;++i) for (int j=i;j<n;++j) {
        const auto &cell=entry(i,j);
        Word factor=geometry[i]*geometry[j]*(i==j?1:2);
        Wide negative,term;
        if (__builtin_sub_overflow(Wide(0),cell.lo,&negative) ||
            __builtin_mul_overflow(std::max(negative,cell.hi),Wide(factor),&term) ||
            __builtin_add_overflow(error,term,&error)) return false;
    }
    Wide result[2];
    if (__builtin_sub_overflow(left.lo,error,&result[0]) ||
        __builtin_add_overflow(left.hi,error,&result[1])) return false;
    std::memcpy(out,result,sizeof(result));
    return true;
}
} // namespace

extern "C" int srp_distance_bound(int n, int u, int v, const Word *geometry, int size,
                                  const Word *weights, int chords, int rows, void *out) noexcept {
    try { return run(n,u,v,geometry,size,weights,chords,rows,out); }
    catch (...) { return 0; }
}
