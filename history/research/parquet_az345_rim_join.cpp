// Whole-rim join census. Input is one consistently oriented disk per line.
// Usage: rim-join Vmax materialization_limit [--min-v V] [--rim R] [--rim-max R]
//               [--length-index] [--save file] < disks
// Each input disk must occur once up to reflection. Its oriented faces are
// whitespace-separated; a face is a comma-separated list of vertex/angle codes.
// We balance the numbers of vertices strictly inside each disk to within one.
// The cap is per (V,r) after all active seam tests; rows marked materialized=0
// still report exhaustive pair and seam counts. A closed map is credited to
// the first materialized rim length where it was found.
#define main az345_disk_main
#include "parquet_az345_disk.cpp"
#undef main
#include <fstream>
#include <unordered_set>
#include <iomanip>
#include <set>

namespace rimjoin {
using U = uint64_t;
struct RimLengths {
    U eq = 0, lt = 0, gt = 0;
    bool impossible = false;
    bool conflicts(const RimLengths &other) const {
        return impossible || other.impossible || (eq & (other.lt | other.gt)) ||
               (lt & (other.eq | other.gt)) || (gt & (other.eq | other.lt));
    }
};
struct Disk {
    vector<Ring> faces;
    Ring words_id, rim, corner;
    int n = 0, orientation = 1;
    U diagonals = 0;
    uint32_t aut = 0;
    RimLengths lengths;
};
int image(int m, int i, int r) { return (m % r + (m < r ? i : r - i)) % r; }
int mult(int a, int b, int r) {
    int off = image(a, b % r, r);
    return off + ((a < r) != (b < r) ? r : 0);
}
int inverse(int a, int r) { return a < r ? (r - a) % r : a; }
int pairbit(int i, int j) {
    if (i > j)
        swap(i, j);
    return j * (j - 1) / 2 + i;
}
RimLengths measure_rim(const Graph &g, const Disk &d) {
    using namespace az345_metric;
    RimLengths result;
    FaceData data(g);
    Vec values;
    vector<int> blocks;
    try {
        if (!solve_lengths(data.vertices, data.angles, d.n, values, &blocks)) {
            result.impossible = true;
            return result;
        }
        // weak[i] contains all edges certified at least as long as edge i.
        // A connected chain with a strict step remains strict.
        Ring ids, code(d.n * d.n, -1);
        for (int i = 0; i < int(blocks.size()); ++i)
            if (blocks[i] >= 0) {
                code[i] = ids.size();
                ids.push_back(i);
            }
        int n = ids.size();
        if (n > 63)
            throw logic_error("edge mask limit");
        vector<U> weak(n), strict(n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                int a = ids[i], b = ids[j];
                if (blocks[a] != blocks[b])
                    continue;
                int compare = (values[b] - values[a]).sign();
                if (compare >= 0)
                    weak[i] |= U(1) << j;
                if (compare > 0)
                    strict[i] |= U(1) << j;
            }
        for (size_t f = 0; f < data.vertices.size(); ++f) {
            const Ring &v = data.vertices[f], &a = data.angles[f];
            if (v.size() != 4 || a[0] == a[2])
                continue;
            for (int k = 0; k < 4; ++k)
                if (a[k] == 3 && a[(k + 1) % 4] == 3) {
                    int big = code[pair_id(v[k], v[(k + 1) % 4], d.n)];
                    for (int t = 1; t < 4; ++t) {
                        int small = code[pair_id(v[(k + t) % 4], v[(k + t + 1) % 4], d.n)];
                        strict[small] |= U(1) << big;
                        weak[small] |= U(1) << big;
                    }
                }
        }
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                if ((weak[i] >> k) & 1) {
                    if ((strict[i] >> k) & 1)
                        strict[i] |= weak[k];
                    else
                        strict[i] |= strict[k];
                    weak[i] |= weak[k];
                }
        int r = d.rim.size();
        Ring edge;
        for (int k = 0; k < r; ++k)
            edge.push_back(code[pair_id(d.rim[k], d.rim[(k + 1) % r], d.n)]);
        for (int j = 1; j < r; ++j)
            for (int i = 0; i < j; ++i) {
                int a = edge[i], b = edge[j];
                U bit = U(1) << pairbit(i, j);
                if ((strict[a] >> b) & 1)
                    result.lt |= bit;
                else if ((strict[b] >> a) & 1)
                    result.gt |= bit;
                else if (((weak[a] >> b) & 1) && ((weak[b] >> a) & 1))
                    result.eq |= bit;
            }
    } catch (const Limit &) {
        return {};
    } // Indeterminate information is a wildcard.
    return result;
}
RimLengths permute_lengths(const RimLengths &s, int m, int r) {
    RimLengths result;
    result.impossible = s.impossible;
    for (int j = 1; j < r; ++j)
        for (int i = 0; i < j; ++i) {
            int a = image(m, m < r ? i : (i + 1) % r, r), b = image(m, m < r ? j : (j + 1) % r, r);
            U src = U(1) << pairbit(i, j), dst = U(1) << pairbit(a, b);
            if (s.eq & src)
                result.eq |= dst;
            if (s.lt & src)
                (a < b ? result.lt : result.gt) |= dst;
            if (s.gt & src)
                (a < b ? result.gt : result.lt) |= dst;
        }
    return result;
}
int corner_id(int count, int sum, int largest) { return (count * 61 + sum) * 5 + largest - 3; }
bool compatible(int x, int y) {
    int xdegree = x / 5 / 61, ydegree = y / 5 / 61, degrees = xdegree + ydegree;
    int sum = (x / 5 % 61) + (y / 5 % 61);
    int largest = max(angle(x % 5 + 3), angle(y % 5 + 3)) / 6;
    return degrees >= 3 && degrees <= 5 && sum < 60 && 2 * largest < sum;
}
int find_word(const Ring &w) {
    for (int i = 0; i < int(words.size()); ++i)
        if (words[i].n == int(w.size()) && equal(w.begin(), w.end(), words[i].a.begin()))
            return i;
    throw runtime_error("unknown face word");
}
Ring disk_code(const Graph &g, int a, int b) {
    int s = 1, d = g.dir[a][b] - 1;
    if (d < 0) {
        s = -1;
        d = g.dir[b][a] - 1;
    }
    vector<pair<int, int>> queue{{d / 8, (d % 8 + (s < 0)) % g.faces[d / 8].v.size()}};
    vector<bool> seen(g.faces.size());
    seen[d / 8] = true;
    array<int, 61> labels;
    labels.fill(-1);
    int next = 0;
    Ring result;
    for (size_t k = 0; k < queue.size(); ++k) {
        auto [f, p] = queue[k];
        auto &face = g.faces[f];
        int n = face.v.size();
        result.push_back(n);
        for (int i = 0; i < n; ++i) {
            int j = (p + i * s + n) % n, v = face.v[j], w = face.v[(j + s + n) % n];
            if (labels[v] < 0)
                labels[v] = next++;
            result.push_back(8 * labels[v] + words[face.word].a[j]);
            int across = (s == 1 ? g.dir[w][v] : g.dir[v][w]) - 1;
            if (across < 0)
                continue;
            int other = across / 8;
            if (!seen[other]) {
                seen[other] = true;
                queue.emplace_back(other, (across % 8 + (s < 0)) % g.faces[other].v.size());
            }
        }
    }
    if (queue.size() != g.faces.size())
        throw runtime_error("disconnected disk");
    return result;
}
Disk parse(const string &line, bool length_index, int rmin, int rmax) {
    Disk d;
    Graph g;
    map<int, int> labels;
    istringstream in(line);
    string face;
    array<int, 61> largest{};
    vector<U> masks;
    while (in >> face) {
        Ring v, w;
        U mask = 0;
        istringstream items(face);
        string item;
        while (getline(items, item, ',')) {
            auto pos = item.find('/');
            if (pos == string::npos)
                throw runtime_error("invalid corner");
            int x = stoi(item.substr(0, pos)), a = stoi(item.substr(pos + 1));
            auto it = labels.emplace(x, labels.size()).first;
            x = it->second;
            if (x >= 60)
                throw runtime_error("vertex limit");
            v.push_back(x);
            w.push_back(a);
            mask |= U(1) << x;
            largest[x] = max(largest[x], a);
        }
        int wi = find_word(w);
        g.push(v, wi, mask);
        masks.push_back(mask);
        d.faces.push_back(v);
        d.words_id.push_back(wi);
    }
    d.n = labels.size();
    int start = -1;
    array<int, 61> next;
    next.fill(-1);
    for (auto &f : g.faces)
        for (size_t i = 0; i < f.v.size(); ++i) {
            int a = f.v[i], b = f.v[(i + 1) % f.v.size()];
            if (!g.dir[b][a]) {
                if (next[a] >= 0)
                    throw runtime_error("nonsimple rim");
                next[a] = b;
                start = a;
            }
        }
    if (start < 0)
        throw runtime_error("missing rim");
    int x = start;
    do {
        d.rim.push_back(x);
        x = next[x];
        if (x < 0 || d.rim.size() > size_t(d.n))
            throw runtime_error("invalid rim");
    } while (x != start);
    int r = d.rim.size();
    if (r < rmin || r > rmax)
        return d;
    Ring sig;
    for (int v : d.rim)
        sig.push_back(corner_id(g.degree[v], g.sum[v] / 6, largest[v]));
    int best = 0;
    Ring minimum = sig;
    for (int m = 1; m < 2 * r; ++m) {
        Ring s;
        for (int j = 0; j < r; ++j)
            s.push_back(sig[image(m, j, r)]);
        if (s < minimum) {
            minimum = std::move(s);
            best = m;
        }
    }
    Ring original = d.rim;
    d.corner = minimum;
    for (int j = 0; j < r; ++j)
        d.rim[j] = original[image(best, j, r)];
    d.orientation = best < r ? 1 : -1;
    auto root = disk_code(g, d.rim[0], d.rim[1]);
    for (int m = 0; m < 2 * r; ++m) {
        if (d.corner[image(m, 0, r)] != d.corner[0])
            continue;
        if (disk_code(g, d.rim[image(m, 0, r)], d.rim[image(m, 1, r)]) == root)
            d.aut |= 1u << m;
    }
    for (U mask : masks)
        for (int i = 0; i < r; ++i)
            if (mask & (U(1) << d.rim[i]))
                for (int j = i + 2; j < r; ++j)
                    if (!(i == 0 && j == r - 1) && (mask & (U(1) << d.rim[j])))
                        d.diagonals |= U(1) << pairbit(i, j);
    if (length_index)
        d.lengths = measure_rim(g, d);
    return d;
}
struct Orbit {
    int d, size;
    bool keep_self;
};
// Relative identifications modulo either disk's symmetries are double cosets.
// Identical disks also admit interchange, sending an alignment to its inverse.
vector<Orbit> orbits(uint32_t ga, uint32_t gb, int r) {
    uint32_t seen = 0;
    vector<Orbit> out;
    for (int d = 0; d < 2 * r; ++d) {
        if ((seen >> d) & 1)
            continue;
        uint32_t orbit = 0;
        for (int a = 0; a < 2 * r; ++a)
            if ((ga >> a) & 1)
                for (int b = 0; b < 2 * r; ++b)
                    if ((gb >> b) & 1)
                        orbit |= 1u << mult(b, mult(d, a, r), r);
        seen |= orbit;
        int inv = inverse(d, r);
        out.push_back(
            {d, __builtin_popcount(orbit), ga != gb || ((orbit >> inv) & 1) || !((seen >> inv) & 1)});
    }
    return out;
}
struct Idx {
    vector<int> ids;
    vector<map<int, Bits>> angles;
    vector<Bits> noncofacial;
    void build(const vector<Disk> &ds, int r, const set<int> &states) {
        int blocks = (ids.size() + 63) / 64;
        angles.resize(r);
        noncofacial.assign(r * (r - 1) / 2, Bits(blocks));
        vector<map<int, Bits>> observed(r);
        for (int k = 0; k < int(ids.size()); ++k) {
            auto &d = ds[ids[k]];
            int block = k / 64;
            U bit = U(1) << (k % 64);
            for (int j = 0; j < r; ++j) {
                auto &v = observed[j][d.corner[j]];
                if (v.empty())
                    v.resize(blocks);
                v[block] |= bit;
            }
            for (size_t j = 0; j < noncofacial.size(); ++j)
                if (!((d.diagonals >> j) & 1))
                    noncofacial[j][block] |= bit;
        }
        for (int j = 0; j < r; ++j)
            for (int x : states) {
                auto &v = angles[j][x];
                v.assign(blocks, 0);
                for (auto &[y, ys] : observed[j])
                    if (compatible(x, y))
                        for (int k = 0; k < blocks; ++k)
                            v[k] |= ys[k];
            }
    }
};
struct Totals {
    U pairs = 0, alignments = 0, raw_orbits = 0, angular = 0, angular_orbits = 0,
      topological_orbits = 0, length_orbits = 0;
    U distinct = 0, fold_length = 0, advance = 0, deferred = 0;
};
string closed_key(const Graph &g) {
    array<int, 5> freq{};
    for (auto &f : g.faces)
        ++freq[species[f.word]];
    int kind = -1;
    for (int k = 0; k < 5; ++k)
        if (freq[k] && (kind < 0 || freq[k] < freq[kind]))
            kind = k;
    Ring best;
    for (int i = 0; i < int(g.faces.size()); ++i) {
        auto &f = g.faces[i];
        if (species[f.word] != kind)
            continue;
        int n = f.v.size();
        for (int s : {1, -1})
            for (int j = 0; j < n; ++j) {
                bool ok = true;
                for (int t = 0; t < n; ++t)
                    if (words[f.word].a[(j + t * s + n) % n] != seeds[kind][t]) {
                        ok = false;
                        break;
                    }
                if (ok) {
                    auto k = flag_code(g, i, j, s);
                    if (best.empty() || k < best)
                        best = std::move(k);
                }
            }
    }
    return string(best.begin(), best.end());
}
void materialize(const Disk &a, const Disk &b, int m, unordered_set<string> &seen, Totals &t,
                 ostream *save) {
    Graph g;
    int r = a.rim.size();
    for (size_t i = 0; i < a.faces.size(); ++i) {
        U mask = 0;
        for (int v : a.faces[i])
            mask |= U(1) << v;
        g.push(a.faces[i], a.words_id[i], mask);
    }
    Ring relabel(b.n, -1);
    int nv = a.n;
    for (int i = 0; i < r; ++i)
        relabel[b.rim[image(m, i, r)]] = a.rim[i];
    for (int &x : relabel)
        if (x == -1)
            x = nv++;
    bool flip = a.orientation * b.orientation * (m < r ? 1 : -1) > 0;
    for (size_t i = 0; i < b.faces.size(); ++i) {
        Ring vs = b.faces[i], ws;
        int n = vs.size();
        U mask = 0;
        for (int j = 0; j < n; ++j) {
            ws.push_back(words[b.words_id[i]].a[j]);
            vs[j] = relabel[vs[j]];
            mask |= U(1) << vs[j];
        }
        if (flip) {
            reverse(vs.begin(), vs.end());
            reverse(ws.begin(), ws.end());
        }
        if (!g.intersects(vs, mask))
            throw logic_error("cofacial-bit filter discrepancy");
        g.push(vs, find_word(ws), mask);
    }
    if (!seen.insert(closed_key(g)).second)
        return;
    ++t.distinct;
    for (int i = 0; i < int(g.faces.size()); ++i)
        if (species[g.faces[i].word] == 0 && !g.collar(i))
            return;
    if (!g.lengths_possible() || !az345_partial_gram::possible(g, UINT64_MAX) ||
        !g.directions_possible())
        return;
    ++t.fold_length;
    FaceData data(g);
    auto v = az345_metric::evaluate(data.vertices, data.angles);
    if (v != az345_metric::Verdict::advance && v != az345_metric::Verdict::deferred)
        return;
    if (v == az345_metric::Verdict::advance)
        ++t.advance;
    else
        ++t.deferred;
    if (save) {
        for (size_t i = 0; i < data.vertices.size(); ++i) {
            if (i)
                *save << ' ';
            for (size_t k = 0; k < data.vertices[i].size(); ++k) {
                if (k)
                    *save << ',';
                *save << data.vertices[i][k] << '/' << data.angles[i][k];
            }
        }
        *save << '\n';
    }
}
Totals join(const vector<Disk> &a, const vector<Disk> &b, int r, bool same, bool lengths, U cap,
            unordered_set<string> &seen, ostream *save) {
    Totals t;
    t.pairs = same ? U(a.size()) * (a.size() + 1) / 2 : U(a.size()) * b.size();
    t.alignments = t.pairs * 2 * r;
    set<int> states;
    for (auto &d : a)
        states.insert(d.corner.begin(), d.corner.end());
    map<uint32_t, Idx> index;
    for (int i = 0; i < int(b.size()); ++i) {
        auto &g = index[b[i].aut];
        g.ids.push_back(i);
    }
    for (auto &[k, g] : index)
        g.build(b, r, states);
    map<pair<uint32_t, uint32_t>, vector<Orbit>> orbit_cache;
    auto walk = [&](bool enumerate) {
        for (int x = 0; x < int(a.size()); ++x) {
            auto &left = a[x];
            array<RimLengths, 20> lengths_in_right;
            if (lengths)
                for (int m = 0; m < 2 * r; ++m)
                    lengths_in_right[m] = permute_lengths(left.lengths, m, r);
            for (auto &[g, right] : index) {
                int lo =
                    same ? lower_bound(right.ids.begin(), right.ids.end(), x) - right.ids.begin() : 0;
                if (lo == int(right.ids.size()))
                    continue;
                bool diagonal = same && right.ids[lo] == x;
                auto key = make_pair(left.aut, g);
                auto it = orbit_cache.find(key);
                if (it == orbit_cache.end())
                    it = orbit_cache.emplace(key, orbits(left.aut, g, r)).first;
                for (auto orb : it->second) {
                    if (!enumerate)
                        t.raw_orbits += right.ids.size() - lo - (diagonal && !orb.keep_self);
                    const U *angle_tests[10], *diag_tests[45];
                    int nt = 0;
                    for (int j = 0; j < r; ++j)
                        angle_tests[j] = right.angles[image(orb.d, j, r)].at(left.corner[j]).data();
                    for (int j = 1; j < r; ++j)
                        for (int i = 0; i < j; ++i)
                            if ((left.diagonals >> pairbit(i, j)) & 1) {
                                diag_tests[nt++] =
                                    right.noncofacial[pairbit(image(orb.d, i, r), image(orb.d, j, r))]
                                        .data();
                            }
                    int end = (right.ids.size() + 63) / 64;
                    for (int k = lo / 64; k < end; ++k) {
                        U bits = angle_tests[0][k];
                        if (k == lo / 64)
                            bits &= ~U(0) << (lo % 64);
                        for (int j = 1; j < r && bits; ++j)
                            bits &= angle_tests[j][k];
                        if (!bits)
                            continue;
                        if (!enumerate)
                            t.angular += U(__builtin_popcountll(bits)) * orb.size;
                        if (diagonal && !orb.keep_self && k == lo / 64)
                            bits &= ~(U(1) << (lo % 64));
                        if (!enumerate)
                            t.angular_orbits += __builtin_popcountll(bits);
                        for (int j = 0; j < nt && bits; ++j)
                            bits &= diag_tests[j][k];
                        if (!enumerate)
                            t.topological_orbits += __builtin_popcountll(bits);
                        if (enumerate || lengths)
                            while (bits) {
                                int j = __builtin_ctzll(bits);
                                bits &= bits - 1;
                                auto &disk = b[right.ids[64 * k + j]];
                                if (lengths && lengths_in_right[orb.d].conflicts(disk.lengths))
                                    continue;
                                if (enumerate)
                                    materialize(left, disk, orb.d, seen, t, save);
                                else
                                    ++t.length_orbits;
                            }
                    }
                }
            }
        }
    };
    walk(false);
    if (!lengths)
        t.length_orbits = t.topological_orbits;
    if (t.length_orbits <= cap)
        walk(true);
    return t;
}
} // namespace rimjoin

int main(int argc, char **argv) {
    using namespace rimjoin;
    try {
        if (argc < 3)
            throw runtime_error("usage: rim-join Vmax materialization_limit [--min-v V] [--rim R] "
                                "[--rim-max R] [--length-index] [--save file]");
        int vmax = stoi(argv[1]), vmin = 4, rmin = 3, rmax = vmax;
        bool lengths = false;
        U cap = stoull(argv[2]);
        ofstream file;
        for (int i = 3; i < argc; ++i) {
            string f = argv[i];
            if (f == "--length-index") {
                lengths = true;
                continue;
            }
            if (++i >= argc)
                throw runtime_error("missing option argument");
            if (f == "--min-v")
                vmin = stoi(argv[i]);
            else if (f == "--rim")
                rmin = rmax = stoi(argv[i]);
            else if (f == "--rim-max")
                rmax = stoi(argv[i]);
            else if (f == "--save") {
                file.open(argv[i]);
                if (!file)
                    throw runtime_error("save open error");
            } else
                throw runtime_error("unknown option");
        }
        if (vmax > 10 || vmin < 4 || vmin > vmax)
            throw runtime_error("requires 4 <= Vmin <= Vmax <= 10");
        load_words();
        load_collars();
        map<pair<int, int>, vector<Disk>> shelves;
        string line;
        while (getline(cin, line))
            if (!line.empty()) {
                Disk d = parse(line, lengths, rmin, min(rmax, vmax));
                int r = d.rim.size();
                if (r >= rmin && r <= min(rmax, vmax) && d.n <= vmax)
                    shelves[{d.n, r}].push_back(std::move(d));
            }
        cout << "V rim nA nB disksA disksB pairs alignments raw_orbits angular angular_orbits "
                "topology_orbits length_orbits materialized new_closed new_fold_length new_advance "
                "new_deferred seconds\n";
        for (int v = vmin; v <= vmax; ++v) {
            unordered_set<string> seen;
            for (int r = 3; r <= v; ++r) {
                if (r < rmin || r > rmax)
                    continue;
                int na = (v + r) / 2, nb = v + r - na;
                auto &a = shelves[{na, r}], &b = shelves[{nb, r}];
                auto start = chrono::steady_clock::now();
                auto t = join(a, b, r, na == nb, lengths, cap, seen, file.is_open() ? &file : nullptr);
                cout << v << ' ' << r << ' ' << na << ' ' << nb << ' ' << a.size() << ' ' << b.size()
                     << ' ' << t.pairs << ' ' << t.alignments << ' ' << t.raw_orbits << ' ' << t.angular
                     << ' ' << t.angular_orbits << ' ' << t.topological_orbits << ' ' << t.length_orbits
                     << ' ' << (t.length_orbits <= cap) << ' ' << t.distinct << ' ' << t.fold_length
                     << ' ' << t.advance << ' ' << t.deferred << ' ' << fixed << setprecision(3)
                     << chrono::duration<double>(chrono::steady_clock::now() - start).count() << endl;
            }
        }
        return 0;
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 2;
    }
}
