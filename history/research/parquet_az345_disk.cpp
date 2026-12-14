// Grow face-labelled spherical maps by filling the complementary disk of one facet.
// The disk peeler also handles a new facet that touches several boundary arcs.
#define PARQUET_CAP_LIBRARY
#include "parquet_small_z_3355_cap_census.cpp"
#include "parquet_az345_zrings.hpp"
#include "parquet_az345_native_filter.hpp"
#include "parquet_az345_partial_gram.hpp"
#include "parquet_az345_direction_gram.hpp"
#include <numeric>

namespace {
const vector<Ring> seeds{{6, 6, 3, 3}, {3, 6, 3, 6}, {5, 5, 5, 5, 5}, {4, 4, 4, 4}, {3, 3, 3}};
vector<int> species;
vector<int> seed_word;

void load_words() {
    for (size_t kind = 0; kind < seeds.size(); ++kind) {
        auto initial = seeds[kind], w = initial;
        seed_word.push_back(words.size());
        do {
            Word entry{};
            entry.n = w.size();
            copy(w.begin(), w.end(), entry.a.begin());
            // The disk collar table uses the corner angle as its label.
            entry.rot = entry.a;
            words.push_back(entry);
            species.push_back(kind);
            rotate(w.begin(), w.begin() + 1, w.end());
        } while (w != initial);
    }
}

void load_collars() {
    const auto rows = az345_rings::oriented();
    stringstream input;
    input << rows.size() << ' ';
    for (const auto &row : rows)
        for (auto packed : row) {
            Ring fan;
            while (packed) {
                fan.push_back(packed & 15);
                packed >>= 4;
            }
            input << fan.size() << ' ';
            for (auto it = fan.rbegin(); it != fan.rend(); ++it)
                input << *it << ' ';
        }
    zdom.load(input, 4);
}

// From an oriented flag, walk the dual in breadth-first order and rename vertices
// on first appearance. The resulting string is complete for a rooted labelled map.
Ring flag_code(const Graph &g, int first, int pos, int sign) {
    vector<bool> seen(g.faces.size());
    seen[first] = true;
    vector<pair<int, int>> todo{{first, pos}};
    array<int, 61> label;
    label.fill(-1);
    int next = 0;
    Ring result;
    for (size_t i = 0; i < todo.size(); ++i) {
        const auto [fi, start] = todo[i];
        const Face &f = g.faces[fi];
        const int m = f.v.size();
        result.push_back(m);
        for (int j = 0; j < m; ++j) {
            const int slot = (start + sign * j + m) % m;
            const int a = f.v[slot], b = f.v[(slot + sign + m) % m];
            if (label[a] < 0)
                label[a] = next++;
            result.push_back(8 * label[a] + words[f.word].a[slot]);
            const int dart = (sign > 0 ? g.dir[b][a] : g.dir[a][b]) - 1;
            if (dart < 0)
                throw logic_error("open map at canonicalization");
            const int other = dart / 8;
            if (!seen[other]) {
                seen[other] = true;
                todo.emplace_back(other, (dart % 8 + (sign < 0)) % g.faces[other].v.size());
            }
        }
    }
    if (todo.size() != g.faces.size())
        throw logic_error("disconnected map");
    return result;
}

bool canonical_root(const Graph &g, int kind) {
    const Ring &seed = seeds[kind];
    const int m = seed.size();
    const Ring baseline = flag_code(g, 0, 0, 1);
    for (size_t i = 0; i < g.faces.size(); ++i) {
        const auto &f = g.faces[i];
        if (species[f.word] != kind)
            continue;
        for (int sign : {1, -1})
            for (int pos = 0; pos < m; ++pos) {
                if (!i && sign == 1 && !pos)
                    continue;
                bool matches = true;
                for (int j = 0; j < m; ++j)
                    if (words[f.word].a[(pos + sign * j + m) % m] != seed[j]) {
                        matches = false;
                        break;
                    }
                if (matches && flag_code(g, i, pos, sign) < baseline)
                    return false;
            }
    }
    return true;
}

void print_faces(const Graph &g) {
    for (size_t i = 0; i < g.faces.size(); ++i) {
        if (i)
            cout << ' ';
        const auto &f = g.faces[i];
        for (size_t j = 0; j < f.v.size(); ++j) {
            if (j)
                cout << ',';
            cout << f.v[j] << '/' << words[f.word].a[j];
        }
    }
    cout << '\n';
}

struct FaceData {
    az345_metric::FaceList vertices, angles;
    explicit FaceData(const Graph &g) {
        vertices.reserve(g.faces.size());
        angles.reserve(g.faces.size());
        for (const auto &face : g.faces) {
            vertices.push_back(face.v);
            const auto &w = words[face.word];
            angles.emplace_back(w.a.begin(), w.a.begin() + w.n);
        }
    }
};

bool has_positive_lengths(const Graph &g, int n) {
    FaceData data(g);
    az345_metric::Vec lengths;
    try {
        return az345_metric::solve_lengths(data.vertices, data.angles, n, lengths);
    } catch (const az345_metric::Limit &) {
        return true;
    } // retain unproved branches
}

struct Totals {
    uint64_t nodes = 0, rooted = 0, accepted = 0, z_cut = 0, z_open = 0, length_cut = 0,
             length_open = 0;
    uint64_t star_cut = 0, star_open = 0, direction_cut = 0, direction_open = 0,
             proportional_gram_open = 0, linear_gram_open = 0;
};
void add_count(uint64_t &value, uint64_t amount = 1) {
    if (amount > UINT64_MAX - value)
        throw overflow_error("disk shard count exceeded uint64");
    value += amount;
}
void grow(int kind, int vertices, int residue, int modulus, int split_depth, const string &mode, bool emit,
          Totals &total) {
    const int m = seeds[kind].size();
    if (vertices < m)
        return;
    Search s;
    s.start_vertices = m;
    s.original = 1;
    s.target = vertices - m;
    s.mode = 0;
    s.limit = UINT64_MAX;
    const bool partial_gram = (mode == "gram" || mode == "gram-metric" || mode == "gram-linear");
    const bool closed_metric = (mode == "metric" || mode == "staged" || partial_gram);
    // Exhaust the marked corners early. Deterministic choices are essential to
    // counting one growth history per rooted map.
    s.rim_order_after = 0;
    s.depth = split_depth;
    s.shard_id = residue;
    s.shards = modulus;
    Ring v(m);
    iota(v.begin(), v.end(), 0);
    s.graph.push(v, seed_word[kind], (uint64_t(1) << m) - 1);
    reverse(v.begin() + 1, v.end());
    s.allow_word = [&](int wi) { return species[wi] >= kind; };
    s.allow_patch = [&](uint64_t affected, bool open) {
        if (mode == "raw")
            return true;
        for (int f = int(s.graph.faces.size()) - 1; f >= 0; --f) {
            const auto &face = s.graph.faces[f];
            if ((face.mask & affected) && species[face.word] == 0 && !s.graph.collar(f)) {
                add_count(total.z_cut);
                add_count(total.z_open, open);
                return false;
            }
        }
        if (mode == "length" || closed_metric) {
            if (!s.graph.lengths_possible() ||
                (mode == "metric" && open && !has_positive_lengths(s.graph, vertices))) {
                add_count(total.length_cut);
                add_count(total.length_open, open);
                return false;
            }
        }
        if (partial_gram) {
            if (!az345_partial_gram::possible(s.graph, affected)) {
                add_count(total.star_cut);
                add_count(total.star_open, open);
                return false;
            }
            if (!s.graph.directions_possible()) {
                add_count(total.direction_cut);
                add_count(total.direction_open, open);
                return false;
            }
            if ((mode == "gram-metric" || mode == "gram-linear") && open) {
                FaceData data(s.graph);
                auto verdict = az345_metric::partial_lengths_gram(data.vertices, data.angles, vertices);
                if (verdict == az345_metric::Verdict::reject_length) {
                    add_count(total.length_cut);
                    add_count(total.length_open);
                    return false;
                }
                if (verdict == az345_metric::Verdict::reject_gram) {
                    add_count(total.proportional_gram_open);
                    return false;
                }
                if (mode == "gram-linear" &&
                    az345_metric::partial_direction_gram(data.vertices, data.angles, vertices) == az345_metric::Verdict::reject_gram) {
                    add_count(total.linear_gram_open);
                    return false;
                }
            }
        }
        return true;
    };
    s.on_closed = [&] {
        if (!canonical_root(s.graph, kind))
            return;
        add_count(total.accepted);
        if (emit)
            print_faces(s.graph);
        if (closed_metric) {
            FaceData data(s.graph);
            az345_filter_map(data.vertices, data.angles);
        }
    };
    s.run({v}, 0);
    if (s.exceeded)
        throw overflow_error("disk node count exceeded uint64");
    add_count(total.nodes, s.nodes);
    add_count(total.rooted, s.solutions);
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 5)
            throw invalid_argument("usage: disks V residue modulus raw|angular|length|staged|metric|gram|gram-metric|gram-linear");
        const int n = stoi(argv[1]), r = stoi(argv[2]), m = stoi(argv[3]);
        const string mode = argv[4];
        if (n < 4 || n > 60 || m < 1 || r < 0 || r >= m ||
            (mode != "raw" && mode != "angular" && mode != "length" && mode != "staged" &&
             mode != "metric" && mode != "gram" && mode != "gram-metric" && mode != "gram-linear"))
            throw invalid_argument("invalid vertex count, residue, or mode");
        load_words();
        if (mode != "raw")
            load_collars();
        const char *diagnostic = getenv("AZ345_DISK_QA");
        const bool emit = diagnostic && string(diagnostic) == "1";
        int split_depth = 2;
        if (const char *setting = getenv("AZ345_SPLIT_DEPTH")) {
            string value(setting);
            size_t end = 0;
            split_depth = stoi(value, &end);
            if (end != value.size() || split_depth < 1 || split_depth > 10)
                throw invalid_argument("AZ345_SPLIT_DEPTH must be an integer from 1 to 10");
        }
        Totals t;
        for (size_t kind = 0; kind < seeds.size(); ++kind)
            grow(kind, n, r, m, split_depth, mode, emit, t);
        cerr << "AZ345_DISK vertices=" << n << " mode=" << mode << " residue=" << r << " modulus=" << m
             << " nodes=" << t.nodes << " rooted=" << t.rooted << " accepted=" << t.accepted
             << " z_cut=" << t.z_cut << " z_open=" << t.z_open << " length_cut=" << t.length_cut
             << " length_open=" << t.length_open;
        if (mode == "gram" || mode == "gram-metric" || mode == "gram-linear")
            cerr << " star_cut=" << t.star_cut << " star_open=" << t.star_open
                 << " direction_cut=" << t.direction_cut << " direction_open=" << t.direction_open
                 << " proportional_gram_open=" << t.proportional_gram_open;
        if (mode == "gram-linear")
            cerr << " linear_gram_open=" << t.linear_gram_open;
        cerr << '\n';
        if (mode == "metric" || mode == "staged" || mode == "gram" || mode == "gram-metric" || mode == "gram-linear")
            az345_filter_summary(cerr);
        return 0;
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 2;
    }
}
