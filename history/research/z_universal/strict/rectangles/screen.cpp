// Test forbidden rectangle collars, ordered by index, with d=2.
#define WIDE_FOLDS
#define main unused_growth_main
#include "../../comparison/vertex_growth.cpp"
#undef main

int main(int argc,char **argv) {
    if (argc != 6) throw runtime_error("table first last limit output");
    read_data(argv[1]);
    int first = stoi(argv[2]), last = stoi(argv[3]);
    limit = stoull(argv[4]);
    if (string(argv[5]) != "-") {
        output.exceptions(ios::badbit | ios::failbit);
        output.open(argv[5]);
    }
    for (auto &q: price) {
        int p=q.need[5],h=q.need[7],r=q.need[4];
        q = Quota{};
        q.need[0] = r ? h : 0;
        q.need[1] = 2*p+5*h;
    }
    ledger=Ledgers{};
    Quota q; q.need[0]=4; q.need[1]=120;
    ledger.insert(0,q);
    fill(begin(ledger.triangles),end(ledger.triangles),1);
    fill(begin(ledger.quads),end(ledger.quads),1);
    lower=1;
    for(int i=first;i<=last;++i){
        root_family=i;
        closed=nodes=weighted=fold_rejects=cut=visits[0]=0;
        State s;
        s.live=1;
        vector<int> init;
        for (int w:root.at(i)){
            s.pay(w);
            init.push_back(add(s,w));
        }
        for (int j=0;j<int(init.size());j++)
            link(s,init[j],prev_d[init[(j+1)%init.size()]]);
        visit(s);
        cout << i << ' ' << nodes << ' ' << closed << ' ' << cut << endl;
    }
}
