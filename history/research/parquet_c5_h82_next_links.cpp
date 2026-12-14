// Extend the compulsory first-layer faces against the complete angular Z-belt table.
// The table at a panel only touches the two wedge pairs at its ends. Build
// a transfer matrix for each coarse panel and search the five domains cyclically.
// Usage: python3.10 research/parquet_c5_h82_gram.py | h82-next-links input.csv > output.csv
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"

namespace next_links {
using h82::Layer;
using PairMask = std::bitset<16>;
struct Transfer {
    bool panel, left, right;
};
Transfer table[2][16][16];
int wedge_index(int i, int which) { return 6 + 2 * i + which; }

void prepare() {
    load_words();
    load_collars();
    h82::wedge_word = {h82::word_id({3, 3, 3}), h82::word_id({3, 6, 3, 6}), h82::word_id({3, 3, 6, 6}),
                       h82::word_id({3, 6, 6, 3})};
    h82::panel_z = h82::word_id({3, 3, 6, 6});
    for (int panel = 0; panel < 2; ++panel)
        for (int x = 0; x < 16; ++x)
            for (int y = 0; y < 16; ++y) {
                Layer r{};
                r[0] = 16 * panel + x;
                r[1] = y;
                Graph g;
                h82::build(g, r);
                table[panel][x][y] = {g.collar(1), g.collar(wedge_index(0, 1)),
                                      g.collar(wedge_index(1, 0))};
            }
}

// An orientation is only needed at a local transfer. Repeated wedges are
// retained as a domain shared between both incident transfers.
PairMask domain(int left, int right) {
    PairMask result;
    for (int pair = 0; pair < 16; ++pair)
        if ((pair / 4 != 0) == left && (pair % 4 != 0) == right)
            result.set(pair);
    return result;
}

struct Answer {
    bool panel = false, all = false, length = false, tips = false;
};
bool forced(int p, int left, int right) {
    int a = left % 4, b = right / 4;
    return !p && (a == 1 || a == 2) && (b == 1 || b == 3);
}
struct Test {
    array<PairMask, 5> domains;
    array<int, 5> p, pairs{};
    Answer found;
    void walk(int i, bool panel_ok, bool all_ok) {
        if (found.tips)
            return;
        if (i == 5) {
            auto final = table[p[4]][pairs[4]][pairs[0]];
            if (!(panel_ok && final.panel))
                return;
            found.panel = true;
            if (!(all_ok && final.left && final.right))
                return;
            found.all = true;
            Layer r;
            unsigned mask = 0;
            for (int j = 0; j < 5; ++j) {
                r[j] = 16 * p[j] + pairs[j];
                if (forced(p[j], pairs[j], pairs[(j + 1) % 5]))
                    mask |= 1u << j;
            }
            if (!h82::length_possible(r))
                return;
            found.length = true;
            if (!(mask & ((mask << 1) | (mask >> 4))))
                found.tips = true;
            return;
        }
        for (int q = 0; q < 16; ++q)
            if (domains[i].test(q)) {
                bool panel = panel_ok, all = all_ok;
                if (i) {
                    auto cut = table[p[i - 1]][pairs[i - 1]][q];
                    panel &= cut.panel;
                    all &= cut.left && cut.right;
                    if (!panel || (!all && found.panel))
                        continue;
                }
                pairs[i] = q;
                walk(i + 1, panel, all);
            }
    }
};
} // namespace next_links
int main(int argc, char **argv) {
    using namespace next_links;
    if (argc != 2)
        return 2;
    if (!cin.read(reinterpret_cast<char *>(h82::lengths.data()), h82::lengths.size()) || cin.peek() != EOF)
        return 2;
    prepare();
    ifstream src(argv[1]);
    if (!src)
        return 2;
    string line;
    getline(src, line);
    array<int, 5> totals{};
    cout << "cyclic_triples,panel_Z_link,all_Z_links,positive_lengths,adjacent_tip\n";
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
            if (word.size() != 3)
                return 2;
            t.p[i] = word[0] == 'Q';
            t.domains[i] = domain(word[1] == 'Q', word[2] == 'Q');
        }
        t.walk(0, true, true);
        auto s = t.found;
        ++totals[0];
        totals[1] += s.panel;
        totals[2] += s.all;
        totals[3] += s.length;
        totals[4] += s.tips;
        cout << shape << ',' << s.panel << ',' << s.all << ',' << s.length << ',' << s.tips << '\n';
    }
    cerr << "input panel all positive adjacent_tips";
    for (auto n : totals)
        cerr << ' ' << n;
    cerr << '\n';
}
