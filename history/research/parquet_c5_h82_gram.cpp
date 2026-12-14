// Replay the native open-patch Gram tests on every D5 orbit of the H82 first layer.
// Input is the exact length-feasibility table from parquet_c5_h82_gram.py.
// c++ -O3 -pthread -std=c++17 research/parquet_c5_h82_gram.cpp -o /tmp/h82-gram
// python3.10 research/parquet_c5_h82_gram.py | /tmp/h82-gram 6
#define main az345_census_main
#include "parquet_az345_disk.cpp"
#undef main
#include <atomic>
#include <future>
#include <thread>

namespace h82 {
using Layer = array<int, 5>;
using Counts = array<uint64_t, 6>;
array<unsigned char, 32768> lengths;
array<int, 4> wedge_word;
int panel_z;
constexpr array<int, 4> mirror{0, 1, 3, 2};

// Wedge order in the face cycle is apex, incoming spoke tip, ..., outgoing tip.
// The relation compares incoming vs outgoing spoke lengths. 0:=, 1:<, 2:>, 3:free.
constexpr array<int, 4> relation{0, 3, 2, 1};
int compose(int a, int b) {
    if (!a || a == b) return b;
    if (!b) return a;
    return 3;
}

bool length_possible(const Layer &row) {
    int key = 0, triangles = 0;
    for (int cell : row) {
        triangles = 2 * triangles + (cell < 16);
        key = 4 * key + compose(relation[(cell / 4) % 4], relation[cell % 4]);
    }
    return lengths[32 * key + triangles] != 0;
}

bool canonical(const Layer &row) {
    for (int shift = 0; shift < 5; ++shift) {
        for (int sign : {1, -1}) {
            for (int j = 0; j < 5; ++j) {
                int i = (shift + sign * j + 5) % 5;
                int value = row[i];
                if (sign == -1) {
                    int previous = (i + 4) % 5;
                    value = (row[previous] & 16) + 4 * mirror[row[i] % 4] + mirror[(row[i] / 4) % 4];
                }
                if (value < row[j]) return false;
                if (value > row[j]) break;
            }
        }
    }
    return true;
}

int word_id(Ring face) {
    for (size_t w = 0; w < words.size(); ++w)
        if (size_t(words[w].n) == face.size() && equal(face.begin(), face.end(), words[w].a.begin()))
            return int(w);
    throw logic_error("invalid face word");
}

void attach(Graph &g, const Ring &cycle, int w) {
    uint64_t mask = 0;
    for (int v : cycle) mask |= uint64_t(1) << v;
    g.push(cycle, w, mask);
}

void build(Graph &g, const Layer &row) {
    array<int, 5> left, right, middle;
    int next = 5;
    attach(g, {0,1,2,3,4}, seed_word[2]);
    for (int i = 0; i < 5; ++i) {
        int j = (i + 1) % 5;
        right[i] = next++;
        if (row[i] < 16) {
            left[j] = right[i];
            attach(g, {j, i, right[i]}, seed_word[4]);
        } else {
            left[j] = next++;
            attach(g, {j, i, right[i], left[j]}, panel_z);
        }
        middle[i] = next++;
    }
    for (int i = 0; i < 5; ++i) {
        auto wedge = [&](int t, int a, int b) {
            if (t == 0) attach(g, {i, a, b}, wedge_word[t]);
            else attach(g, {i, a, next++, b}, wedge_word[t]);
        };
        wedge((row[i] / 4) % 4, left[i], middle[i]);
        wedge(row[i] % 4, middle[i], right[i]);
    }
}

Counts test_first(int first) {
    Counts counts{};
    Layer row{};
    row[0] = first;
    Graph graph;
    auto visit = [&](auto &&self, int pos) -> void {
        if (pos < 5) {
            for (row[pos] = 0; row[pos] < 32; ++row[pos]) self(self, pos + 1);
            return;
        }
        if (!canonical(row)) return;
        ++counts[0];
        if (!length_possible(row)) return;
        ++counts[1];
        build(graph, row);
        if (!az345_partial_gram::possible(graph, UINT64_MAX)) ++counts[2];
        else if (!graph.directions_possible()) ++counts[3];
        else {
            unsigned tips = 0;
            for (int i = 0; i < 5; ++i) {
                const auto &panel = graph.faces[1+i].v;
                if (panel.size() == 3 && graph.sum[panel.back()] == 300)
                    tips |= 1u << i;
            }
            if (tips) ++counts[4];
            if (tips & ((tips << 1) | (tips >> 4))) ++counts[5];
        }
        while (!graph.faces.empty()) graph.pop();
    };
    visit(visit, 1);
    return counts;
}
}

#ifndef H82_GRAM_LIBRARY
int main(int argc, char **argv) {
    using namespace h82;
    if (argc != 2) { cerr << "usage: h82-gram workers < length-table\n"; return 2; }
    int workers = stoi(argv[1]);
    if (workers < 1 || workers > 32) return 2;
    if (!cin.read(reinterpret_cast<char*>(lengths.data()), lengths.size()) ||
        cin.peek() != EOF || *max_element(lengths.begin(), lengths.end()) > 1) {
        cerr << "expected 32768 binary length verdicts\n"; return 2;
    }
    load_words();
    wedge_word = {word_id({3,3,3}), word_id({3,6,3,6}), word_id({3,3,6,6}), word_id({3,6,6,3})};
    panel_z = word_id({3,3,6,6});
    atomic<int> next{0};
    vector<future<Counts>> jobs;
    for (int i = 0; i < workers; ++i)
        jobs.emplace_back(async(launch::async, [&] {
            Counts sum{};
            for (int group; (group = next.fetch_add(1)) < 32;) {
                auto c = test_first(group);
                for (size_t j = 0; j < sum.size(); ++j) sum[j] += c[j];
            }
            return sum;
        }));
    Counts totals{};
    for (auto &job : jobs) {
        auto c = job.get();
        for (size_t j = 0; j < c.size(); ++j) totals[j] += c[j];
    }
    if (totals[0] != 3359552 || totals[1] != 3177130) throw logic_error("orbit/length control failed");
    cout << "{\"first_layers\":" << totals[0] << ",\"positive_shared_lengths\":" << totals[1]
         << ",\"rejected_star_gram\":" << totals[2] << ",\"rejected_direction_support\":" << totals[3]
         << ",\"survivors\":" << totals[1]-totals[2]-totals[3]
         << ",\"at_least_one_forced_tip\":" << totals[4]
         << ",\"adjacent_forced_tips\":" << totals[5]
         << ",\"survive_adjacent_tip_test\":" << totals[1]-totals[2]-totals[3]-totals[5] << "}\n";
}
#endif
