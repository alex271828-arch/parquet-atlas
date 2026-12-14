"""Terminal search with chord budgets and propagation around each open disk."""
import shutil
import charged
import parallel
from term_search import edit, collect


def strengthen(folder):
    shutil.copy(parallel.HERE/'rim.hpp',folder/'rim.hpp')
    edit(folder/'worker.hpp',[
        ('    bool fresh[max_darts];','''    bool fresh[max_darts];
    int pos[max_darts], before[max_darts], succ[max_darts], deg[max_darts], width[max_darts];'''),
        ('            a.hole[d]=holes;', '''            int from=d;
            a.pos[d]=k;
            a.before[d]=K;
            a.hole[d]=holes;'''),
        ('        } while (d!=start);','''            a.succ[from]=d;
        } while (d!=start);
        a.width[holes]=k;
        a.deg[holes]=K;'''),
        ('void visit(State &s) {','#include "rim.hpp"\nvoid visit(State &s) {'),
        ('    // A partner is an existing','''    rim::Domains domains;
    if (!domains.compute(s,a)) return;
    // A partner is an existing'''),
        ('if ((a.cell[d] & a.cell[b]) && pairable(a, d, b))',
         '''if (domains.all[d].has(word[b]) && domains.all[b].has(word[d]) &&
                (a.cell[d] & a.cell[b]) && rim::chord(a,d,b) && pairable(a,d,b))'''),
        ('auto next = trie[a.end_path[d]].after & trie[a.start_path[d]].before;',
         'auto next = domains.fresh[d] & domains.all[d];'),
        ('            Jobs ok = s.allows(b);\n            if (ok && (!batched || (extension(a, d, b) & ok)))\n                temp[n++] = b;',
         '            temp[n++] = b;')
    ])


def build(folder):
    charged.build(folder)
    strengthen(folder)


if __name__=='__main__':
    parallel.main(build,collect,__doc__)

