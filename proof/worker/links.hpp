#pragma once
// Screen complete maps by intersecting the local link constraints on
// each shared edge. This uses only the outward dyadic functions in
// dyadic.hpp. No timeout or insufficient resolution can imply exclusion.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace closed_links {
using namespace std;
#include "dyadic.hpp"
bool compatible_signs(Star &) { return true; }

struct Fan {
    string word;
    int edge[5];
};
using Box = vector<A>;
vector<Fan> fans;
long long count_boxes;
int depth_used;
Box seed;

bool narrow(Box& x) {
    for (int loop = 0; loop < 15; ++loop) {
        bool changed = false;
        for (const auto& f : fans) {
            int n = f.word.size();
            for (int shift = 0; shift < (n == 3 ? 1 : n); ++shift) {
                Star s{f.word, {}};
                for (int i = 0; i < n; ++i) {
                    s.a[i] = x[f.edge[(i+shift)%n]];
                    s.w[i] = f.word[(i+shift)%n];
                }
                if (!solve(s)) return false;
                for (int i = 0; i < n; ++i) {
                    A& a = x[f.edge[(i+shift)%n]];
                    A old = a;
                    if (!a.meet(s.a[i])) return false;
                    if (a.c.l-old.c.l > S/100000 || old.c.u-a.c.u > S/100000)
                        changed = true;
                }
            }
        }
        if (!changed) break;
    }
    return true;
}

bool reject(Box x, int depth) {
    ++count_boxes;
    depth_used = max(depth_used, depth);
    if (!narrow(x)) return true;
    // Prefer wide intervals at a four-sector link. The cutoffs only
    // cause a return of "open", with an approximate seed for recognition.
    Int width = S/200000;
    int pick = -1;
    auto consider = [&](int e) {
        auto t = x[e].c;
        if (t.u-t.l > width) {
            pick = e;
            width = t.u-t.l;
        }
    };
    for (const auto& f : fans)
        if (f.word.size() == 4)
            for (int i = 0; i < 4; ++i) consider(f.edge[i]);
    if (pick < 0)
        for (int e = 0; e < int(x.size()); ++e) consider(e);
    if (pick < 0 || depth >= 200 || count_boxes >= 10000) {
        seed = x;
        return false;
    }
    A old = x[pick];
    Int mid = (old.c.l + old.c.u)/2;
    x[pick].c.l = mid;
    if (x[pick].tighten() && !reject(x, depth+1)) return false;
    x[pick] = old;
    x[pick].c.u = mid;
    return !x[pick].tighten() || reject(x, depth+1);
}

int run() {
    setup();
    enabled = false;
    int id, n, m;
    while (cin >> id >> n >> m) {
        if (n < 4 || n > 60 || m < 6 || m > 174) return 1;
        fans.resize(n);
        for (auto& f : fans) {
            if (!(cin >> f.word) || f.word.size() < 3 || f.word.size() > 5) return 1;
            for (int i = 0; i < int(f.word.size()); ++i) {
                if (string("3456").find(f.word[i]) == string::npos ||
                    !(cin >> f.edge[i]) || f.edge[i] < 0 || f.edge[i] >= m) return 1;
            }
        }
        count_boxes = depth_used = 0;
        bool excluded = reject(Box(m), 0);
        cout << id << " " << excluded << " " << count_boxes << " " << depth_used;
        if (!excluded)
            for (const A& a : seed) cout << " " << double(a.c.l+a.c.u)/(2*S);
        cout << '\n' << flush;
    }
    return cin.eof() ? 0 : 1;
}
}  // namespace closed_links
