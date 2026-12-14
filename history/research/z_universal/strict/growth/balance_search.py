"""Run the rim search with partial pentagon and trapezoid closure equations."""
import shutil

import parallel
import rim_search
from term_search import edit, collect


def add_balance(folder):
    shutil.copy(parallel.HERE/'balance.hpp',folder/'balance.hpp')
    edit(folder/'metric.hpp',[
      ('bool side_lengths(', '#include "balance.hpp"\nbool side_lengths('),
      ('int strict[max_darts][2], count = 0;', '''int strict[max_darts][2], count = 0;
    balance::Pentagon ps[max_darts/3];
    int np=0;'''),
      ('        if (w[0] == 108 || n < 3) continue;  // Leave pentagons to the exact length test.', '''        if (w[0]==108) {
            if (n>=3) {
                auto &p=ps[np++]; p.n=0;
                if(s.twin[e[n-1]]<0) p.e[p.n++]=prev_d[first];
                for(int j=0;j<n;j++) p.e[p.n++]=e[j];
            }
            continue;
        }
        // In 33 the bordering sides are equal for both T and Z.
        // In 66 they are the two legs. In 44 they are opposite.
        if(n==2 && w[0]==w[1]) join(prev_d[first],e[1]);
        if(n<3) continue;'''),
      ('    for (int i = 0; i < count; ++i)', '''    if(!balance::possible(s.dart_count,find,strict,count,ps,np)) return false;
    for (int i = 0; i < count; ++i)''')])


def build(folder):
    rim_search.build(folder)
    add_balance(folder)


if __name__=='__main__':
    parallel.main(build,collect,__doc__)

