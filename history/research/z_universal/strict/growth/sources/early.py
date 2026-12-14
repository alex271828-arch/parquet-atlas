"""Use the same interval link contractor before the map closes."""
from pathlib import Path
import sys,shutil,argparse
Q=Path(__file__).resolve().parent
G=Q.parent
sys.path.insert(0,str(G))
import profile_rim,parallel,rim_search,balance_search,term_search
from term_search import edit


def insert(t):
    code=(G.parent/'rectangles/collar.cpp').read_text()
    (t/'dyadic.hpp').write_text(code[code.index('// Closed dyadic'):code.index('// At a reference polygon')])
    shutil.copy(Q/'narrow.hpp',t/'narrow.hpp')
    edit(t/'worker.hpp',[('#include "rim.hpp"','#include <cmath>\n#include "rim.hpp"\n#include "narrow.hpp"'),
            ('    if (!a.count) {\n        s.live = ledger.exact', '    if (!narrow::valid(s,a)) return;\n    if (!a.count) {\n        s.live = ledger.exact')])
    profile_rim.build(t)


def build(t,order,src=None):
    if src:
        t.mkdir(exist_ok=True,parents=True)
        for f in ['parallel.cpp','menu.json','table',*(g.name for g in src.glob('*.hpp'))]:
            shutil.copy(src/f,t/f)
    elif order=='by-R':
        term_search.build(t)
        rim_search.strengthen(t)
        balance_search.add_balance(t)
    else:balance_search.build(t)
    insert(t)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--reuse',type=Path)
    p.add_argument('--order',choices=['front','by-R'],default='by-R')
    a=p.parse_args()
    build(a.folder,a.order,a.reuse)
