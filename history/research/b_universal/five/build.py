"""Angular worker for a reduced base over T,R,A,P,Z. No positive length assumption."""
from pathlib import Path
import sys,json,os,subprocess,shlex,shutil
from itertools import product
from collections import Counter
from time import monotonic
HERE=Path(__file__).resolve().parent
Z=HERE.parents[1]/'z_universal'
G=Z/'strict/growth'
sys.path.insert(0,str(G/'sources'))
from early import parallel,edit,rim_search,insert
from run import angular_rings,diagram,pack,write_table,charge

def reduced(kind,r):
    if kind=='P':
        return not all(w in ((108,120,120),(108,60,108,60)) for w in r)
    if kind=='R':
        return not all(len(w)==3 and sorted(w)==[90,108,120] for w in r)
    if kind=='Z':
        assert [w[0] for w in r]==[60,60,120,120]
        return not (r[2][1]==120 and r[3][-1]==120)
    return True

def menu(t):
    stars=tuple(v for n in (3,4,5) for v in product((60,90,108,120),repeat=n)
                if 2*max(v)<sum(v)<360)
    rings=[r for kind,r in angular_rings('PRTAZ',stars) if reduced(kind,r)]
    rings.sort(key=lambda r:-len(r))
    print('rings',len(rings),flush=True)
    domains,_=diagram(rings,128,sum(len(r)==5 for r in rings))
    rows=pack(domains)
    def order(r):
        w=r['fans']
        return (int(len(w)!=4 or w[0][0]==w[2][0]),-sum(map(charge,w)),sum(map(len,w)),tuple(w))
    rows.sort(key=order)
    nr=sum(order(r)[0]==0 for r in rows)
    job=dict(inventory=dict(Z=2,P=10),histogram=(4,0,0),rows=rows,roots=nr)
    words,roots=write_table(t/'table',[job],128,128)
    if len(roots)!=nr:raise RuntimeError('roots')
    print('menu',len(words),len(rows),nr,flush=True)
    (t/'menu.json').write_text(json.dumps([words,[r['fans'] for r in roots],dict(stars=len(stars),raw=len(rings),retained=len(rows),roots=nr)]))

def build(t,create=True):
    t.mkdir(parents=True,exist_ok=True)
    if create:menu(t)
    parallel.compile_worker(t)
    parallel.prepare(t)
    rim_search.strengthen(t)
    insert(t)
    edit(t/'parallel.cpp',[('hi = lo;','hi = 12;'),('lo < 3 || lo > 12','lo < 0 || lo > hi'),
        ('Jobs(1) << (d-3)','Jobs(1) << d'),('ledger.insert(d-3,','ledger.insert(d,'),
        ('(sector[root[i][0]] == 90)','(root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]])')])
    edit(t/'worker.hpp',[('    if (!side_lengths(s, a)) return;',''),('a.trapezoids < 2','a.trapezoids < 1')])
    shutil.copy(HERE/'flex.hpp',t/'flex.hpp')
    edit(t/'narrow.hpp',[('bool valid(const ::State &s,::Work &a){','#include "flex.hpp"\nbool valid(const ::State &s,::Work &a){'),('    return true;\n}\n}', '    return flex::filter(s,a,iv);\n}\n}')])
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-O3','-std=c++20','parallel.cpp','-o','search'],cwd=t,check=True)

if __name__=='__main__':
    build(Path(sys.argv[1]).resolve(),len(sys.argv)<3)

