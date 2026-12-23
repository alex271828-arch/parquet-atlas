// Bound a scalar prefix over one closed chart of the signed fold circle.
#include "interval_kernel.hpp"
#include <stdexcept>
#include <locale>

struct Gate { int op, a, b; I constant; };
// Comparison codes: 0 is >, 1 is =, 2 is >= (its zero boundary is retained).
struct Test { int equal, a, b; };
struct Height { int node, rad; };
struct Cell { int level; uint64_t x; };

// At level <= 45, indices fit uint64_t and every endpoint and midpoint
// of [-1,1] is an exact binary64 dyadic (at most 46 significant bits).
// Keep the height-branch limit independent of this subdivision limit.
constexpr int MAX_DEPTH=45;
constexpr int MAX_HEIGHTS=30;

struct Program {
    int chart;
    vector<Gate> nodes;
    vector<vector<int>> stages;
    vector<vector<Test>> tests;
    vector<Height> heights;
    vector<I> values, centers, derivatives;
    vector<unsigned char> smooth, center_valid;
    I co, si, co_center, si_center, co_derivative, si_derivative;
    I offsets;
    uint64_t sign_trials=0, taylor_tightenings=0;
    bool interrupted=false;
    uint64_t sign_budget;

    // Both arguments enclose the same fixed-constant real function. Centered
    // bounds are used only when that branch is defined and differentiable
    // throughout the entire hinge cell. Otherwise retain the natural bound.
    bool tighten(int i) {
        if (!smooth[i] || !center_valid[i] || !finite(values[i]) ||
            !finite(centers[i]) || !finite(derivatives[i])) return true;
        I centered=centers[i]+derivatives[i]*offsets;
        if (!finite(centered)) return true;
        double lo=max(values[i].l,centered.l), hi=min(values[i].u,centered.u);
        if (lo>hi) throw domain_error("Disjoint enclosures for a smooth gate");
        if (lo>values[i].l || hi<values[i].u) ++taylor_tightenings;
        values[i]={lo,hi};
        return true;
    }
    bool gate(int i) {
        const auto &g=nodes[i];
        bad=false;
        if (g.op==0) {
            values[i]=centers[i]=g.constant;derivatives[i]=C(0);
            smooth[i]=center_valid[i]=1;
        } else if (g.op==1 || g.op==2) {
            bool cosine=g.op==1;
            values[i]=cosine?co:si;
            centers[i]=cosine?co_center:si_center;
            derivatives[i]=cosine?co_derivative:si_derivative;
            smooth[i]=center_valid[i]=1;
        } else {
            I a=values[g.a], b=values[g.b], am=centers[g.a], bm=centers[g.b];
            I da=derivatives[g.a], db=derivatives[g.b];
            bool cv=center_valid[g.a] && center_valid[g.b];
            bool sm=smooth[g.a] && smooth[g.b];
            switch(g.op) {
            case 3:
                values[i]=a+b;centers[i]=cv?am+bm:whole();derivatives[i]=sm?da+db:whole();break;
            case 4:
                values[i]=a-b;centers[i]=cv?am-bm:whole();derivatives[i]=sm?da-db:whole();break;
            case 5:
                values[i]=g.a==g.b?sq(a):a*b;
                centers[i]=cv?(g.a==g.b?sq(am):am*bm):whole();
                derivatives[i]=sm?(g.a==g.b?C(2)*a*da:da*b+a*db):whole();break;
            case 6:
                values[i]=a/b;
                cv=cv && finite(bm) && (bm.l>0 || bm.u<0);
                sm=sm && finite(b) && (b.l>0 || b.u<0);
                centers[i]=cv?am/bm:whole();
                derivatives[i]=sm?(da*b-a*db)/sq(b):whole();break;
            default:throw runtime_error("Invalid scalar operation");
            }
            center_valid[i]=cv && finite(centers[i]);
            smooth[i]=sm && center_valid[i] && finite(derivatives[i]) && finite(values[i]);
        }
        return tighten(i);
    }
    bool possible(int stage) {
        for (int i:stages[stage]) if (!gate(i)) return false;
        for (const auto &t:tests[stage]) {
            const I a=values[t.a],b=values[t.b];
            if (finite(a)&&finite(b)&&(t.equal==1?a.l>b.u||b.l>a.u:(t.equal==2?a.u<b.l:a.u<=b.l))) return false;
        }
        if (stage==int(heights.size())) return true;
        const auto &h=heights[stage];
        I rad=values[h.rad];
        if (finite(rad)&&rad.u<0) return false;
        if (++sign_trials>sign_budget) {interrupted=true;return true;}
        bad=false;I mag=rootI(rad);
        bool cv=center_valid[h.rad] && finite(centers[h.rad]) && centers[h.rad].l>=0;
        bad=false;I midmag=cv?rootI(centers[h.rad]):whole();
        cv=cv&&finite(midmag);
        bool sm=smooth[h.rad] && cv && finite(rad) && rad.l>0 && finite(mag) && mag.l>0;
        for (int sign: {1,-1}) {
            values[h.node]=sign==1?mag:-mag;
            centers[h.node]=sign==1?midmag:-midmag;
            center_valid[h.node]=cv;
            derivatives[h.node]=sm?derivatives[h.rad]/(C(2)*values[h.node]):whole();
            smooth[h.node]=sm && finite(derivatives[h.node]);
            if (tighten(h.node) && possible(stage+1)) return true;
            if (finite(mag)&&mag.u==0) break;
        }
        return false;
    }
    bool test(const Cell &c) {
        interrupted=false;
        double width=ldexp(2.,-c.level);
        double lo=-1+c.x*width;
        I t={lo,lo+width},q=sq(t),den=C(1)+q;
        I tm=C(lo+width/2),qm=sq(tm),denm=C(1)+qm;
        I sign=chart?C(-1):C(1);
        co=sign*(C(1)-q)/den;si=C(2)*t/den;
        co_center=sign*(C(1)-qm)/denm;si_center=C(2)*tm/denm;
        co_derivative=sign*C(-4)*t/sq(den);
        si_derivative=C(2)*(C(1)-q)/sq(den);
        offsets={-width/2,width/2};
        return possible(0);
    }
};


// A chart is excluded only when the DFS exhausted all its cells. Every
// rejected leaf contributes a disjoint dyadic interval of known length.
static int check_chart(const char* program, int chart, int depth, uint64_t signs,
                       uint64_t budget, uint64_t* stats) {
    if (!program || !stats || chart<0 || chart>1 || depth<0 || depth>MAX_DEPTH ||
        !signs || !budget) return 2;
    volatile double tiny=numeric_limits<double>::denorm_min();
    if (fegetround()!=FE_TONEAREST || !(tiny+tiny>tiny)) return 3;
    istringstream f(program);
    f.imbue(locale::classic());
    Program p;
    p.chart=chart;
    p.sign_budget=signs;
    int folds,n,k,nt;
    if (!(f>>folds>>n>>k) || folds!=1 || n<1 || k<0 || k>MAX_HEIGHTS) return 2;
    p.stages.resize(k+1);p.tests.resize(k+1);
    p.values.resize(n);p.centers.resize(n);p.derivatives.resize(n);
    p.smooth.resize(n);p.center_valid.resize(n);
    vector<int> ready(n);
    int height_count=0;
    for (int i=0;i<n;++i) {
        Gate g;
        int stage;
        if (!(f>>g.op>>g.a>>g.b>>stage>>g.constant.l>>g.constant.u) || stage<0 || stage>k ||
            g.op<0 || g.op>7 || !finite(g.constant)) return 2;
        if ((g.op==1 || g.op==2) && g.a!=0) return 2;
        if (g.op>=3 && g.op<=6 && (g.a<0 || g.a>=i || g.b<0 || g.b>=i ||
                                    ready[g.a]>stage || ready[g.b]>stage)) return 2;
        if (g.op==7) ++height_count;
        else p.stages[stage].push_back(i);
        p.nodes.push_back(g);
        ready[i]=stage;
    }
    if (height_count!=k) return 2;
    for (int j=0;j<k;++j) {
        Height h;
        if (!(f>>h.node>>h.rad) || h.node<0 || h.node>=n || h.rad<0 || h.rad>=h.node ||
            p.nodes[h.node].op!=7 || ready[h.node]!=j+1 || ready[h.rad]>j) return 2;
        p.heights.push_back(h);
    }
    if (!(f>>nt) || nt<0) return 2;
    for (int i=0;i<nt;++i) {
        int stage;Test t;
        if (!(f>>stage>>t.equal>>t.a>>t.b) || stage<0 || stage>k || t.a<0 || t.a>=n ||
            t.b<0 || t.b>=n || t.equal<0 || t.equal>2 || ready[t.a]>stage || ready[t.b]>stage)
            return 2;
        p.tests[stage].push_back(t);
    }
    if (!(f>>ws).eof()) return 2;

    vector<Cell> pending={{0,0}};
    uint64_t visited=0,cuts=0,splits=0,covered=0;
    while (!pending.empty() && visited<budget) {
        Cell c=pending.back();
        ++visited;
        if (!p.test(c)) {
            pending.pop_back();
            covered+=uint64_t(1)<<(depth-c.level);
            ++cuts;
            continue;
        }
        if (p.interrupted || c.level>=depth) break;
        ++splits;
        pending.back()={c.level+1,2*c.x+1};
        pending.push_back({c.level+1,2*c.x});
    }
    if (1+splits!=pending.size()+cuts) return 2;
    uint64_t length=covered;
    for (const auto &c:pending) length+=uint64_t(1)<<(depth-c.level);
    if (length!=(uint64_t(1)<<depth)) return 2;
    stats[0]=visited;
    stats[1]=cuts;
    stats[2]=splits;
    stats[3]=pending.size();
    stats[4]=p.sign_trials;
    stats[5]=p.taylor_tightenings;
    stats[6]=covered;
    return 0;
}

extern "C" int srp_symbolic(const char *program, int chart, int depth, uint64_t signs,
                            uint64_t budget, uint64_t *stats) noexcept {
    try {
        return check_chart(program,chart,depth,signs,budget,stats);
    } catch (const domain_error &) {
        return 3;
    } catch (...) {
        return 2;
    }
}
