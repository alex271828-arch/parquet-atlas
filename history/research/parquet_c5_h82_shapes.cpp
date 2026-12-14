// c++ -O3 -std=c++17 research/parquet_c5_h82_shapes.cpp -o /tmp/h82-shapes
// python3.10 research/parquet_c5_h82_gram.py | /tmp/h82-shapes > h82-shapes.csv
// A triple records outgoing edge panel, incoming wedge, outgoing wedge.
#define H82_GRAM_LIBRARY
#include "parquet_c5_h82_gram.cpp"

namespace {
using h82::Layer;
constexpr int shape_count = 1 << 15;

// Store a five-triple word in reading order, most significant triple first.
int encode(const Layer &cells) {
    int code = 0;
    for (int c : cells) code = 8*code + c;
    return code;
}

Layer decode(int code) {
    Layer cells{};
    for (int i = 4; i >= 0; --i) {
        cells[i] = code % 8;
        code /= 8;
    }
    return cells;
}

int representative(int code) {
    Layer cells = decode(code);
    int least = code;
    for (int shift = 0; shift < 5; ++shift) {
        Layer forward, reverse;
        for (int i = 0; i < 5; ++i) {
            forward[i] = cells[(shift+i) % 5];
            int corner = (shift-i+5) % 5;
            // The reversal swaps the wedges and makes the preceding edge outgoing.
            int previous = (corner+4) % 5;
            int wedges = cells[corner] % 4;
            reverse[i] = (cells[previous] & 4) + 2*(wedges % 2) + wedges/2;
        }
        least = min({least, encode(forward), encode(reverse)});
    }
    return least;
}

struct Counts {
    int raw = 0;
    int positive = 0;
    int after_tips = 0;
};
}

int main() {
    if (!cin.read(reinterpret_cast<char*>(h82::lengths.data()), h82::lengths.size()) ||
        cin.peek() != EOF || *max_element(h82::lengths.begin(), h82::lengths.end()) > 1) {
        cerr << "expected shared-length table on standard input\n";
        return 2;
    }
    array<int, shape_count> keys;
    for (int i = 0; i < shape_count; ++i) keys[i] = representative(i);
    array<Counts, shape_count> rows{};
    Layer typed{};
    auto visit = [&](auto &&self, int depth) -> void {
        if (depth < 5) {
            for (typed[depth] = 0; typed[depth] < 32; ++typed[depth]) self(self, depth+1);
            return;
        }
        if (!h82::canonical(typed)) return;
        Layer cells;
        for (int i = 0; i < 5; ++i) {
            int c = typed[i];
            cells[i] = 4*(c >= 16) + 2*((c & 12) != 0) + ((c & 3) != 0);
        }
        Counts &row = rows[keys[encode(cells)]];
        ++row.raw;
        if (!h82::length_possible(typed)) return;
        ++row.positive;
        unsigned forced = 0;
        for (int i = 0; i < 5; ++i) {
            int outgoing = typed[i] % 4, incoming = (typed[(i+1) % 5]/4) % 4;
            if (typed[i] < 16 && (outgoing == 1 || outgoing == 2) && (incoming == 1 || incoming == 3))
                forced |= 1u << i;
        }
        if (!(forced & ((forced << 1) | (forced >> 4)))) ++row.after_tips;
    };
    visit(visit, 0);

    Counts totals{}, nonempty{};
    cout << "cyclic_triples,typed_first_layers,positive_shared_lengths,surviving_adjacent_tip_test\n";
    for (int key = 0; key < shape_count; ++key) {
        const auto &r = rows[key];
        if (!r.raw) continue;
        auto cells = decode(key);
        for (int i = 0; i < 5; ++i) {
            if (i) cout << ' ';
            for (int bit : {4,2,1}) cout << ((cells[i] & bit) ? 'Q' : 'T');
        }
        cout << ',' << r.raw << ',' << r.positive << ',' << r.after_tips << '\n';
        totals.raw += r.raw;
        totals.positive += r.positive;
        totals.after_tips += r.after_tips;
        ++nonempty.raw;
        nonempty.positive += (r.positive > 0);
        nonempty.after_tips += (r.after_tips > 0);
    }
    if (totals.raw != 3359552 || totals.positive != 3177130 || totals.after_tips != 2957298 ||
        nonempty.raw != ((1 << 15) + 4*8 + 5*256)/10)
        throw logic_error("typed census or binary Burnside control failed");
    cerr << "shapes=" << nonempty.raw << " positive=" << nonempty.positive
         << " after_tips=" << nonempty.after_tips << '\n';
}
