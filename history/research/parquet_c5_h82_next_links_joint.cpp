// Correlate the angular Z-collars through the same exterior sectors at each
// shared rim vertex, then test both ends of every edge of the exposed rim.
// The 85 gap IDs 0..84 encode ordered words of length 0 through 3 on 3..6.
// A private rim vertex can have four missing sectors; it is eliminated locally.
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"
#include <bitset>

namespace joint {
using h82::Layer;
using Mask = unsigned __int128;
struct Fan {
    Ring pre, suf;
    bool complete = false;
};
struct Map {
    array<Mask, 85> rows{};
    bool any() const {
        for (auto a : rows)
            if (a)
                return true;
        return false;
    }
};
constexpr int mode_count = 2;
Map station[mode_count][8][16][16];
struct Gap {
    int first, last;
};
vector<Gap> gap;
vector<array<Ring, 4>> belts;
vector<Ring> full_words;
bool full_mode = false;

int id(const Ring &word) {
    int lo = 0, raw = 0;
    for (auto x : word) {
        lo = 4 * lo + 1;
        raw = 4 * raw + x - 3;
    }
    return lo + raw;
}
void gap_ids(Ring &s) {
    int index = id(s);
    if (index >= int(gap.size()))
        gap.resize(index + 1);
    gap[index] = s.empty() ? Gap{0, 0} : Gap{s.front(), s.back()};
    if (s.size() == 4)
        return;
    for (int a : {3, 4, 5, 6}) {
        s.push_back(a);
        gap_ids(s);
        s.pop_back();
    }
}
bool edge(int a, int b) {
    if (!a || !b)
        return true; // an exposed edge might instead be identified
    int x = gap[a].last, y = gap[b].first;
    return x == y || (x == 3 && y == 6) || (x == 6 && y == 3);
}
vector<int> gaps(const Graph &g, int x) {
    vector<int> out;
    Ring word;
    auto make = [&](auto &&self, int s, int d, int largest) -> void {
        if (d >= 3 && 2 * largest < s)
            out.push_back(id(word));
        if (d == 5)
            return;
        for (int a : {3, 4, 5, 6}) {
            int v = angle(a);
            if (s + v >= 360)
                continue;
            word.push_back(a);
            self(self, s + v, d + 1, max(v, largest));
            word.pop_back();
        }
    };
    int longest = 0;
    for (const auto &face : g.faces)
        for (int i = 0; i < words[face.word].n; ++i)
            if (face.v[i] == x)
                longest = max(longest, angle(words[face.word].a[i]));
    make(make, g.sum[x], g.degree[x], longest);
    return out;
}
Fan visible(const Graph &g, int f, int k) {
    const auto &face = g.faces[f];
    int n = face.v.size(), x = face.v[k];
    int p = face.v[(k + n - 1) % n], start = p, q = face.v[(k + 1) % n];
    Fan a;
    while (p != q && g.dir[x][p]) {
        int dart = g.dir[x][p] - 1;
        const auto &other = g.faces[dart / 8];
        int j = dart % 8, m = other.v.size();
        a.pre.push_back(full_mode ? words[other.word].rot[j] : words[other.word].a[j]);
        p = other.v[(j + m - 1) % m];
    }
    if (p == q) {
        a.complete = true;
        return a;
    }
    while (q != start && g.dir[q][x]) {
        int dart = g.dir[q][x] - 1;
        const auto &other = g.faces[dart / 8];
        int m = other.v.size(), j = (dart % 8 + 1) % m;
        a.suf.push_back(full_mode ? words[other.word].rot[j] : words[other.word].a[j]);
        q = other.v[(j + 1) % m];
    }
    reverse(a.suf.begin(), a.suf.end());
    return a;
}
int missing(const Fan &a, const Ring &full) {
    int k = a.pre.size(), l = a.suf.size(), n = full.size();
    if (k + l > n || (a.complete && k != n) || !equal(a.pre.begin(), a.pre.end(), full.begin()) ||
        !equal(a.suf.rbegin(), a.suf.rend(), full.rbegin()))
        return -1;
    Ring rem(full.begin() + k, full.end() - l);
    if (full_mode)
        for (int &q : rem)
            q = full_words.at(q).front();
    return id(rem);
}
// The requested vertices are in forward order around the exterior of this face.
// Once a private gap (when present) has been eliminated, only its two ends
// communicate with the rest of the first layer.
array<Map, 2> relation(const Graph &g, int f, const Ring &at) {
    const auto &fc = g.faces[f];
    int m = fc.v.size();
    array<Map, 2> out;
    auto add = [&](int a, int priv, int b) {
        if (a >= 85 || b >= 85)
            throw logic_error("shared vertex had only one face");
        out[0].rows[a] |= Mask(1) << b;
        if (priv < 0 ? edge(a, b) : edge(a, priv) && edge(priv, b))
            out[1].rows[a] |= Mask(1) << b;
    };
    if (species[fc.word] != 0) {
        auto a = gaps(g, fc.v[at.front()]), b = gaps(g, fc.v[at.back()]);
        auto middle = at.size() == 3 ? gaps(g, fc.v[at[1]]) : vector<int>{-1};
        for (auto i : a)
            for (auto j : middle)
                for (auto k : b)
                    add(i, j, k);
        return out;
    }
    const auto &w = words[fc.word];
    int off = 0;
    while (w.a[off] != 6 || w.a[(off + 1) % 4] != 6)
        ++off;
    array<Fan, 4> fans;
    for (int k = 0; k < 4; ++k)
        fans[k] = visible(g, f, k);
    for (auto &r : belts) {
        array<int, 4> e{};
        bool ok = true;
        for (int k = 0; k < 4; ++k) {
            int v = (off + k) % 4;
            e[v] = missing(fans[v], r[k]);
            if (e[v] < 0) {
                ok = false;
                break;
            }
        }
        if (ok)
            add(e[at.front()], at.size() == 3 ? e[at[1]] : -1, e[at.back()]);
    }
    if (out[0].any() != g.collar(f))
        throw logic_error("catalogue validation failed");
    return out;
}
int pop(Mask &p) {
    uint64_t lo = p;
    int j = lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll(uint64_t(p >> 64));
    p &= p - 1;
    return j;
}
Mask advance(Mask p, const Map &r) {
    Mask z = 0;
    while (p)
        z |= r.rows[pop(p)];
    return z;
}
Map product(const Map &a, const Map &b) {
    Map p;
    for (int i = 0; i < 85; ++i)
        p.rows[i] = advance(a.rows[i], b);
    return p;
}
void load_tables(const char *frontier_file) {
    load_words();
    load_collars();
    h82::wedge_word = {h82::word_id({3, 3, 3}), h82::word_id({3, 6, 3, 6}), h82::word_id({3, 3, 6, 6}),
                       h82::word_id({3, 6, 6, 3})};
    h82::panel_z = h82::word_id({3, 3, 6, 6});
    if (frontier_file) {
        full_mode = true;
        ifstream fin(frontier_file);
        int count = 0;
        fin >> count;
        if (count != 9)
            throw logic_error("wrong word budget");
        for (int i = 0; i < count; ++i) {
            int m;
            fin >> m;
            Ring w(m);
            for (int &x : w)
                fin >> x;
            full_words.push_back(w);
        }
        for (Word &w : words) {
            Ring s(w.a.begin(), w.a.begin() + w.n);
            for (int j = 0; j < w.n; ++j) {
                auto it = find(full_words.begin(), full_words.end(), s);
                if (it == full_words.end())
                    throw logic_error("unknown original rotation");
                w.rot[j] = it - full_words.begin();
                rotate(s.begin(), s.begin() + 1, s.end());
            }
        }
        fin >> count;
        if (count <= 0)
            throw logic_error("missing full Z rows");
        Domain correct;
        stringstream lookup;
        lookup << count << ' ';
        for (int i = 0; i < count; ++i) {
            array<Ring, 4> row;
            for (auto &fan : row) {
                int m;
                fin >> m;
                fan.resize(m);
                lookup << m << ' ';
                for (auto &x : fan) {
                    fin >> x;
                    lookup << x << ' ';
                }
            }
            belts.push_back(row);
        }
        if (!fin)
            throw logic_error("truncated Z table");
        correct.load(lookup, 4);
        zdom = std::move(correct);
    } else
        for (auto packed : az345_rings::oriented()) {
            array<Ring, 4> row;
            for (int k = 0; k < 4; ++k) {
                unsigned n = packed[k];
                while (n) {
                    row[k].push_back(n & 15);
                    n >>= 4;
                }
                reverse(row[k].begin(), row[k].end());
            }
            belts.push_back(row);
        }
    Ring s;
    gap_ids(s);
}
void prepare(const char *frontier_file) {
    load_tables(frontier_file);
    for (int pattern = 0; pattern < (full_mode ? 8 : 2); ++pattern)
        for (int x = 0; x < 16; ++x)
            for (int y = 0; y < 16; ++y) {
                int p = pattern & 1;
                Layer r{};
                r[0] = 16 * p + x;
                r[1] = 16 * ((pattern >> 1) & 1) + y;
                r[4] = 16 * (pattern >> 2);
                Graph g;
                h82::build(g, r);
                auto exposed = [&](int f) { return g.faces[f].v.size() == 4 ? Ring{1, 2, 3} : Ring{1, 2}; };
                auto a = relation(g, 7, exposed(7)), b = relation(g, 8, exposed(8));
                if (p) {
                    auto z = relation(g, 1, Ring{2, 3});
                    for (int m = 0; m < mode_count; ++m)
                        station[m][pattern][x][y] = product(product(a[m], z[m]), b[m]);
                } else {
                    for (int m = 0; m < mode_count; ++m)
                        station[m][pattern][x][y] = product(a[m], b[m]);
                }
            }
}
struct Test {
    Layer p{}, pairs{};
    array<vector<int>, 5> opts;
    array<bool, mode_count> found{};
    int tag(int i) const { return p[i] + (full_mode ? 2 * p[(i + 1) % 5] + 4 * p[(i + 4) % 5] : 0); }
    void walk(int j) {
        if (found[1])
            return;
        if (j < 5) {
            for (int q : opts[j]) {
                pairs[j] = q;
                if (j && !station[0][tag(j - 1)][pairs[j - 1]][q].any())
                    continue;
                walk(j + 1);
            }
            return;
        }
        Layer r;
        unsigned mask = 0;
        for (int i = 0; i < 5; ++i) {
            r[i] = 16 * p[i] + pairs[i];
            int a = pairs[i] % 4, b = pairs[(i + 1) % 5] / 4;
            if (!p[i] && (a == 1 || a == 2) && (b == 1 || b == 3))
                mask |= 1u << i;
        }
        if ((mask & ((mask << 1) | (mask >> 4))) || !h82::length_possible(r))
            return;
        for (int m = 0; m < mode_count; ++m) {
            if (found[m])
                continue;
            array<const Map *, 5> maps;
            for (int i = 0; i < 5; ++i)
                maps[i] = &station[m][tag(i)][pairs[i]][pairs[(i + 1) % 5]];
            for (int q = 0; q < 85; ++q) {
                Mask possible = maps[0]->rows[q];
                for (int i = 1; i < 5 && possible; ++i)
                    possible = advance(possible, *maps[i]);
                if (possible & (Mask(1) << q)) {
                    found[m] = true;
                    break;
                }
            }
            if (!found[m])
                return;
        }
    }
};
} // namespace joint
#ifndef H82_JOINT_LIBRARY
int main(int argc, char **argv) {
    using namespace joint;
    if (argc != 2 && argc != 3)
        return 2;
    if (!cin.read(reinterpret_cast<char *>(h82::lengths.data()), h82::lengths.size()) || cin.peek() != EOF)
        return 2;
    prepare(argc == 3 ? argv[2] : nullptr);
    ifstream src(argv[1]);
    if (!src)
        return 2;
    string line;
    getline(src, line);
    array<int, 3> counts{};
    cout << "cyclic_triples,common_rim_gaps,compatible_outer_edge_faces\n";
    while (getline(src, line)) {
        stringstream fields(line);
        string shape, raw, pos, surv;
        getline(fields, shape, ',');
        getline(fields, raw, ',');
        getline(fields, pos, ',');
        getline(fields, surv, ',');
        if (!stoi(surv))
            continue;
        stringstream ss(shape);
        Test t;
        for (int i = 0; i < 5; ++i) {
            string word;
            ss >> word;
            t.p[i] = (word[0] == 'Q');
            for (int h = 0; h < 16; ++h)
                if (bool(h / 4) == (word[1] == 'Q') && bool(h % 4) == (word[2] == 'Q'))
                    t.opts[i].push_back(h);
        }
        t.walk(0);
        ++counts[0];
        counts[1] += t.found[0];
        counts[2] += t.found[1];
        cout << shape << ',' << t.found[0] << ',' << t.found[1] << '\n';
    }
    cerr << "input, shared gap, endpoint types: " << counts[0] << ' ' << counts[1] << ' ' << counts[2]
         << '\n';
}

#endif
