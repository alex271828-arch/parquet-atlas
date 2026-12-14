// Each bit denotes a specific (face inventory, vertex degree histogram).
// A star pays a vector of nonnegative costs. All compatible inventories
// can therefore be updated with a few intersections, without 64 branches.
using Jobs = uint64_t;
constexpr int max_jobs = 64;
struct Ledgers {
    static constexpr int costs = 11;
    Jobs enough[costs][max_darts + 2] = {};
    Jobs triangles[max_darts + 1] = {}, quads[max_darts + 1] = {};
    void insert(int id, const Quota &q) {
        Jobs bit = Jobs(1) << id;
        for (int i = 0; i < costs; ++i) {
            if (q.need[i] > max_darts)
                throw runtime_error("budget too large");
            for (int k = 0; k <= q.need[i]; ++k)
                enough[i][k] |= bit;
        }
        const int u = q.need[6] / 2;
        const int t = (q.need[3] - 2 * u) / 3;
        for (int i = 0; i <= t; ++i)
            triangles[i] |= bit;
        for (int i = 0; i <= q.need[4] / 4 + u; ++i)
            quads[i] |= bit;
    }
    Jobs allows(Jobs jobs, const Quota &used, const Quota &price) const {
        for (int i = 0; i < costs; ++i)
            jobs &= enough[i][used.need[i] + price.need[i]];
        return jobs;
    }
    Jobs exact(Jobs jobs, const Quota &used) const {
        for (int i = 0; i < costs; ++i)
            jobs &= ~enough[i][used.need[i] + 1];
        return jobs;
    }
} ledger;

// A row is one joint outer box from a spherical vertex link. Its i-th
// coordinate describes the outgoing crease at sector i. Cache a projection
// only for EXACTLY the same input word and all of the same domains.
using Box = array<Cells, 5>;
struct Projection {
    int w = -1;
    Box input, output;
};
struct Charts {
    vector<Box> rows[max_words];
    Projection cache[1 << 15];
    void read(istream &in, int w, int degree) {
        int count;
        if (!(in >> count) || count < 0)
            throw runtime_error("box count");
        rows[w].resize(count);
        for (auto &b : rows[w]) {
            // Input starts at the ray before the first sector.
            for (int j = 0; j < degree; ++j)
                if (!(in >> b[(j + degree - 1) % degree]))
                    throw runtime_error("fold mask");
        }
    }
    const Box &project(int w, int degree, const Cells *domains) {
        uint64_t h = w;
        for (int i = 0; i < degree; ++i)
            h = (h ^ uint64_t(domains[i]) ^ uint64_t(domains[i] >> (4 * sizeof(Cells)))) *
                0x9e3779b97f4a7c15ULL;
        Projection &p = cache[h >> 49];
        if (p.w == w && equal(domains, domains + degree, p.input.begin()))
            return p.output;
        p.w = w;
        copy_n(domains, degree, p.input.begin());
        p.output.fill(0);
        for (const Box &b : rows[w]) {
            int i = 0;
            while (i < degree && (domains[i] & b[i]))
                ++i;
            if (i != degree)
                continue;
            for (int j = 0; j < degree; ++j)
                p.output[j] |= domains[j] & b[j];
        }
        return p.output;
    }
} charts;
