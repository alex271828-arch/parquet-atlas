// Terminal rigidity with a fixed boundary and fixed pentagons.
static uint64_t patch_rejects = 0, whole_rejects = 0;
namespace terminal_rank {
constexpr int cap = max_darts/4;
static_assert(cap <= 75, "recheck the Hadamard bound");
struct Row { int l,s,a; };

// Column 0 is frozen. Eliminate modulo a prime.
template<int64_t P>
bool reaches(const Row *rows, int m, int n, int need) {
    int32_t A[cap][cap+2];
    for (int i=0; i<m; ++i) {
        fill_n(A[i],n+1,0);
        ++A[i][rows[i].l];
        --A[i][rows[i].s];
        --A[i][rows[i].a];
    }
    int r=0;
    for (int j=1; j<=n; ++j) {
        if (r+n-j+1<need) return false;
        int p=r;
        while (p<m && !A[p][j]) ++p;
        if (p==m) continue;
        if (r+1==need) return true;
        if (p!=r) swap_ranges(A[p]+j,A[p]+n+1,A[r]+j);
        int64_t a=A[r][j];
        for (int i=r+1; i<m; ++i) if (int64_t b=A[i][j])
            for (int k=j+1; k<=n; ++k)
                A[i][k]=(a*A[i][k]-b*A[r][k])%P;
        ++r;
    }
    return false;
}

bool rank_ok(const Row *rows, int m, int n, bool scaling) {
    int need=n-int(scaling);
    if (need<=0) return true;
    if (need>m) return false;
    if (m>cap || n>cap+1) throw runtime_error("terminal matrix size");
    // Rows are signed units (+1,-1,-1), squared norm <=5. Every minor
    // has absolute value <= 5^(need/2), smaller than our prime product.
    if (reaches<2147483647>(rows,m,n,need)) return true;
    if (need<=26) return false;
    if (reaches<1000000007>(rows,m,n,need)) return true;
    if (need<=52) return false;
    return reaches<1000000009>(rows,m,n,need);
}

template<class Find>
bool possible(const State &s, const Work &a, Find &find, int strict[][2], int count) {
    // The exceptional sum of two triangles has seven vertices and d=12.
    if (s.vertex_count<=7 && (s.live & (Jobs(1)<<9)) &&
        (a.count || (s.vertex_count==7 && a.triangles==2 && a.trapezoids==2 && a.quadrangles==4)))
        return true;
    int index[max_darts];
    fill_n(index,s.dart_count,0);
    bool pentagon=false;
    // scan() numbers open paths first, one per unpaired half-edge.
    for (int d=0; d<s.dart_count; ++d) {
        bool p=sector[word[d]]==108;
        if (a.path_id[d]<a.count || p) index[find(d)]=-1;
        pentagon |= p;
    }
    int n=0;
    for (int d=0; d<s.dart_count; ++d)
        if (find(d)==d) index[d]=index[d]<0 ? 0 : ++n;
    if (!n) return true;
    bool scaling=!a.count && !pentagon;
    if (n-int(scaling)>count/2) return false;
    Row rows[cap];
    int m=0;
    // side_lengths stores (long,leg), (long,short) per Z.
    // A forced quadrangle on an open path has all columns frozen.
    for (int i=0; i<count; i+=2) {
        Row z{index[find(strict[i][0])], index[find(strict[i+1][1])],
              index[find(strict[i][1])]};
        if (z.l || z.s || z.a) {
            if (m>=cap) throw runtime_error("too many completed trapezoids");
            rows[m++]=z;
        }
    }
    return rank_ok(rows,m,n,scaling);
}
}
