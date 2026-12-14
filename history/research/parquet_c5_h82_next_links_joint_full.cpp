// Join unresolved full Z-collars at each open rim vertex and edge. The state
// is an ordered list of entire incident face words rooted at the vertex.
#define H82_JOINT_LIBRARY
#include "parquet_c5_h82_next_links_joint.cpp"
namespace exact {
using h82::Layer;
using joint::full_words;
struct State {
    Ring fan;
    int sum, max_angle;
};
vector<State> states;
unordered_map<int, int> ids;
array<int, 9> step;
const int width = 242; // 1+9+72+160 possible missing words at >=2 existing sectors
using Mask = array<uint64_t, 4>;
struct Relation {
    array<Mask, width> row{};
    bool any() const {
        for (const auto &r : row)
            for (auto v : r)
                if (v)
                    return true;
        return false;
    }
};
Relation stations[2][8][16][16];
void add(Mask &x, int j) { x[j / 64] |= uint64_t(1) << (j % 64); }
Mask advance(const Mask &p, const Relation &r) {
    Mask z{};
    for (int k = 0; k < 4; ++k)
        for (auto u = p[k]; u; u &= u - 1) {
            const auto &s = r.row[64 * k + __builtin_ctzll(u)];
            for (int j = 0; j < 4; ++j)
                z[j] |= s[j];
        }
    return z;
}
Relation join(const Relation &a, const Relation &b) {
    Relation c;
    for (int i = 0; i < width; ++i)
        c.row[i] = advance(a.row[i], b);
    return c;
}
bool compatible(int a, int b) {
    if (!a || !b)
        return true; // a zip might substitute an old face for the next one
    auto l = states[a].fan.back(), r = states[b].fan.front();
    // The exterior face traverses this rim edge from the end to the start.
    return step[r] == l;
}
void init_ids() {
    for (int i = 0; i < 9; ++i) {
        Ring w = full_words[i];
        rotate(w.begin(), w.begin() + 1, w.end());
        step[i] = find(full_words.begin(), full_words.end(), w) - full_words.begin();
    }
    vector<State> all;
    Ring w;
    auto visit = [&](auto &&self, int sum, int high) -> void {
        all.push_back({w, sum, high});
        if (w.size() == 4)
            return;
        for (int j = 0; j < 9; ++j) {
            int a = angle(full_words[j][0]);
            if (sum + a >= 300)
                continue;
            w.push_back(j);
            self(self, sum + a, max(high, a));
            w.pop_back();
        }
    };
    visit(visit, 0, 0);
    for (int priv = 0; priv <= 1; ++priv) {
        for (auto &z : all) {
            if ((z.fan.size() > 3 || z.sum >= 240) != bool(priv))
                continue;
            int ix = states.size();
            ids.emplace(seq(z.fan), ix);
            states.push_back(z);
        }
        if (!priv && states.size() != width)
            throw logic_error("unexpected number of nonprivate exterior words");
    }
}
const vector<int> &allowed(const Graph &g, int v) {
    static map<array<int, 3>, vector<int>> cache;
    int hi = 0;
    for (const auto &f : g.faces)
        for (int t = 0; t < int(f.v.size()); ++t)
            if (f.v[t] == v)
                hi = max(hi, angle(words[f.word].a[t]));
    auto [it, fresh] = cache.try_emplace({g.degree[v], g.sum[v], hi});
    if (fresh)
        for (int i = 0; i < int(states.size()); ++i) {
            auto &s = states[i];
            int k = g.degree[v] + s.fan.size(), sum = g.sum[v] + s.sum;
            if (k >= 3 && k <= 5 && sum < 360 && 2 * max(hi, s.max_angle) < sum)
                it->second.push_back(i);
        }
    return it->second;
}
int missing_word(const joint::Fan &a, const Ring &f) {
    int k = a.pre.size(), l = a.suf.size(), n = f.size();
    if (k + l > n || (a.complete && k != n) || !equal(a.pre.begin(), a.pre.end(), f.begin()) ||
        !equal(a.suf.rbegin(), a.suf.rend(), f.rbegin()))
        return -1;
    auto it = ids.find(seq(Ring(f.begin() + k, f.end() - l)));
    if (it == ids.end())
        throw logic_error("out-of-range missing fan");
    return it->second;
}
array<Relation, 2> relation(const Graph &g, int f, const Ring &at) {
    const auto &fc = g.faces[f];
    array<Relation, 2> a;
    if (species[fc.word] != 0) {
        const auto &left = allowed(g, fc.v[at.front()]), &right = allowed(g, fc.v[at.back()]);
        bool via[10][10]{};
        if (at.size() == 3) {
            for (int mid : allowed(g, fc.v[at[1]])) {
                if (!mid)
                    throw logic_error("two-face minimum at private vertex");
                for (int x = 0; x < 10; ++x)
                    for (int y = 0; y < 10; ++y)
                        if ((x == 9 || step[states[mid].fan.front()] == x) &&
                            (y == 9 || step[y] == states[mid].fan.back()))
                            via[x][y] = true;
            }
        }
        for (int x : left)
            for (int y : right) {
                add(a[0].row[x], y);
                if (at.size() == 3 ? via[x ? states[x].fan.back() : 9][y ? states[y].fan.front() : 9]
                                   : compatible(x, y))
                    add(a[1].row[x], y);
            }
        return a;
    }
    const auto &w = words[fc.word];
    int off = 0;
    while (w.a[off] != 6 || w.a[(off + 1) % 4] != 6)
        ++off;
    array<joint::Fan, 4> fan;
    for (int i = 0; i < 4; ++i)
        fan[i] = joint::visible(g, f, i);
    for (const auto &r : joint::belts) {
        array<int, 4> tags;
        bool ok = true;
        for (int i = 0; i < 4; ++i) {
            int k = (off + i) % 4;
            tags[k] = missing_word(fan[k], r[i]);
            if (tags[k] < 0) {
                ok = false;
                break;
            }
        }
        if (!ok)
            continue;
        int l = tags[at.front()], h = tags[at.back()];
        if (max(l, h) >= width)
            throw logic_error("shared tip with private-length word");
        add(a[0].row[l], h);
        if (at.size() == 3 ? compatible(l, tags[at[1]]) && compatible(tags[at[1]], h) : compatible(l, h))
            add(a[1].row[l], h);
    }
    if (a[0].any() != g.collar(f))
        throw logic_error("independent exact Z-domain test disagrees");
    return a;
}
array<Relation, 2> local(const Graph &g, int pos, bool p) {
    int f1 = 6 + 2 * pos + 1, f2 = 6 + 2 * ((pos + 1) % 5), fp = 1 + pos;
    auto outer = [&](int f) { return g.faces[f].v.size() == 4 ? Ring{1, 2, 3} : Ring{1, 2}; };
    auto a = relation(g, f1, outer(f1)), b = relation(g, f2, outer(f2));
    if (p) {
        auto e = relation(g, fp, Ring{2, 3});
        for (int m = 0; m < 2; ++m)
            a[m] = join(a[m], e[m]);
    }
    return {join(a[0], b[0]), join(a[1], b[1])};
}
void prepare(const char *fn) {
    joint::load_tables(fn);
    init_ids();
    for (int tag = 0; tag < 8; ++tag)
        for (int l = 0; l < 16; ++l)
            for (int h = 0; h < 16; ++h) {
                Layer r{};
                r[0] = 16 * (tag & 1) + l;
                r[1] = 16 * ((tag >> 1) & 1) + h;
                r[4] = 16 * (tag >> 2);
                Graph g;
                h82::build(g, r);
                auto a = local(g, 0, tag & 1);
                for (int m = 0; m < 2; ++m)
                    stations[m][tag][l][h] = a[m];
            }
    // An independent replay on all five sites of nontrivial complete collars,
    // including ones in which the two remote wedge pairs are quadrilaterals.
    unsigned rng = 513285;
    for (int sample = 0; sample < 100; ++sample) {
        Layer r;
        for (auto &c : r) {
            rng = rng * 1664525u + 1013904223u;
            c = (rng >> 16) % 32;
        }
        Graph g;
        h82::build(g, r);
        for (int i = 0; i < 5; ++i) {
            int n = (i + 1) % 5, b = (i + 4) % 5, tag = (r[i] >> 4) + 2 * (r[n] >> 4) + 4 * (r[b] >> 4);
            auto a = local(g, i, r[i] >= 16);
            for (int m = 0; m < 2; ++m)
                if (a[m].row != stations[m][tag][r[i] % 16][r[n] % 16].row)
                    throw logic_error("unexpected remote dependency");
        }
    }
}
struct Test {
    Layer p{}, pairs{};
    array<vector<int>, 5> opts;
    array<bool, 2> found{};
    int tag(int i) const { return p[i] + 2 * p[(i + 1) % 5] + 4 * p[(i + 4) % 5]; }
    void walk(int d) {
        if (found[1])
            return;
        if (d < 5) {
            for (int q : opts[d]) {
                pairs[d] = q;
                if (d && !stations[0][tag(d - 1)][pairs[d - 1]][q].any())
                    continue;
                walk(d + 1);
            }
            return;
        }
        Layer r;
        unsigned tips = 0;
        for (int i = 0; i < 5; ++i) {
            r[i] = 16 * p[i] + pairs[i];
            int x = pairs[i] % 4, y = pairs[(i + 1) % 5] / 4;
            if (!p[i] && (x == 1 || x == 2) && (y == 1 || y == 3))
                tips |= 1u << i;
        }
        if (tips & ((tips << 1) | (tips >> 4)) || !h82::length_possible(r))
            return;
        for (int m = 0; m < 2; ++m) {
            if (found[m])
                continue;
            array<const Relation *, 5> mat;
            for (int i = 0; i < 5; ++i)
                mat[i] = &stations[m][tag(i)][pairs[i]][pairs[(i + 1) % 5]];
            for (int k = 0; k < width; ++k) {
                Mask s = mat[0]->row[k];
                for (int i = 1; i < 5; ++i) {
                    if (!(s[0] | s[1] | s[2] | s[3]))
                        break;
                    s = advance(s, *mat[i]);
                }
                if ((s[k / 64] >> (k % 64)) & 1) {
                    found[m] = true;
                    break;
                }
            }
            if (!found[m])
                return;
        }
    }
};
} // namespace exact
#ifndef H82_FULL_LINKS_LIBRARY
int main(int argc, char **argv) {
    using namespace exact;
    if (argc != 3)
        return 2;
    if (!cin.read(reinterpret_cast<char *>(h82::lengths.data()), h82::lengths.size()) || cin.peek() != EOF)
        return 2;
    prepare(argv[2]);
    ifstream file(argv[1]);
    if (!file)
        return 2;
    string line;
    getline(file, line);
    array<int, 3> stats{};
    cout << "cyclic_triples,common_exterior_face_words,compatible_oriented_edge_faces\n";
    while (getline(file, line)) {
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
            string s;
            ss >> s;
            t.p[i] = (s[0] == 'Q');
            for (int k = 0; k < 16; ++k)
                if (bool(k / 4) == (s[1] == 'Q') && bool(k % 4) == (s[2] == 'Q'))
                    t.opts[i].push_back(k);
        }
        t.walk(0);
        ++stats[0];
        stats[1] += t.found[0];
        stats[2] += t.found[1];
        cout << shape << ',' << t.found[0] << ',' << t.found[1] << '\n';
    }
    cerr << "input shared_full_fans shared_edge_orientations " << stats[0] << ' ' << stats[1] << ' '
         << stats[2] << '\n';
}
#endif
