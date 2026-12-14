// The table uses one common collar menu for all jobs. Its inventory
// header is replaced below by the deficit budgets, before visiting any root.
#define WIDE_FOLDS
#define Z_HOLE_BUDGET
#define main unused_growth_main
#include "worker.hpp"
#undef main

int main(int argc, char **argv) {
    if (argc != 7) throw runtime_error("table roots min_d max_d cap maps");
    read_data(argv[1]);
    const int n = stoi(argv[2]), lo = stoi(argv[3]), hi = stoi(argv[4]);
    if (lo < 3 || hi > 12 || hi < lo || n < 1 || n > int(root.size()))
        throw runtime_error("bad range");
    limit = stoull(argv[5]);
    output.exceptions(ios::badbit | ios::failbit);
    output.open(argv[6]);

    // Bit d-3 represents deficit d. All collars are available for all
    // selected jobs, and exactly the rectangle collars serve as roots.
    ledger = Ledgers{};
    Jobs jobs = 0;
    for (int d = lo; d <= hi; ++d) {
        jobs |= Jobs(1) << (d-3);
        Quota q;
        q.need[0] = 2*d;
        q.need[1] = 120;
        q.need[2] = 5*(12-d);
        ledger.insert(d-3, q);
    }
    for (auto &q : price) {
        int j = q.need[5], h = q.need[7], apex = q.need[3] == 5;
        q = Quota{};
        q.need[0] = h - 2*apex;
        q.need[1] = 2*j + 5*h;
        q.need[2] = j + 5*apex;
    }
    for (auto &p : trie) {
        if (p.longer) p.longer = jobs;
        if (p.terminal) p.terminal = jobs;
        if (p.possible) p.possible = jobs;
    }
    for (int i = 0; i < int(root.size()); ++i) {
        if (bool(required[i]) != (i < n) || (i < n) != (sector[root[i][0]] == 90))
            throw runtime_error("inconsistent root menu");
        if (required[i]) required[i] = jobs;
    }
    fill(begin(ledger.triangles), end(ledger.triangles), jobs);
    fill(begin(ledger.quads), end(ledger.quads), jobs);
    lower = jobs;
    for (int i = 0; i < n; ++i) {
        root_family = i;
        fill_n(visits, max_jobs, 0);
        closed = nodes = weighted = fold_rejects = cut = 0;
        State s;
        s.live = jobs;
        vector<int> init;
        for (int w : root[i]) {
            s.pay(w);
            init.push_back(add(s,w));
        }
        for (int j = 0; j < 4; ++j)
            link(s, init[j], prev_d[init[(j+1)%4]]);
        visit(s);
        cout << i << ' ' << nodes << ' ' << closed << ' ' << cut << endl;
    }
}
