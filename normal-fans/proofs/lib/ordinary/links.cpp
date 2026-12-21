// Restrict all candidates by the separation lemma before using the project's
// closed-map dyadic branch-and-bound. A non-rejection makes no assertion.
#include "closed.hpp"
int main() {
    using namespace closed_links;
    setup();
    ang[8]=from(-root(2)*I(S/2,S/2));
    ang[10]=from(-(1+root(5))*I(S/4,S/4));
    enabled = false;
    int id, n, m;
    while (cin >> id >> n >> m) {
        if (n < 4 || n > 120 || m < 6 || m > 300) return 1;
        fans.resize(n);
        Box x(m);
        bool good = true;
        for (auto& f : fans) {
            if (!(cin >> f.word) || f.word.size() < 3 || f.word.size() > 5) return 1;
            int size = int(f.word.size());
            for (int i = 0; i < size; ++i) {
                if (string("34568:").find(f.word[i]) == string::npos ||
                    !(cin >> f.edge[i]) || f.edge[i] < 0 || f.edge[i] >= m) return 1;
                if (size == 3) continue;
                auto a = sector(f.word[(i+size-1)%size]), b = sector(f.word[i]);
                auto lim = div1(a.c*b.c-I(S/2,S/2), a.s*b.s);
                good &= x[f.edge[i]].meet(A(I(lim.l,S)));
            }
        }
        count_boxes = depth_used = 0;
        bool excluded = !good || reject(x, 0);
        cout << id << " " << excluded << " " << count_boxes << " " << depth_used;
        if (!excluded) {
            cout.precision(16);
            for (const auto& a : seed)
                cout << ' ' << double(a.c.l+a.c.u)/(2*S);
        }
        cout << '\n' << flush;
    }
    return cin.eof() ? 0 : 1;
}
