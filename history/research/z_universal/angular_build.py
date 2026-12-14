"""Generate a least-collar search over the five reduced angle words."""
import sys,os,json,shlex,subprocess
from pathlib import Path
from collections import Counter
from itertools import product
HERE=Path(__file__).resolve().parent
FIVE=HERE.parent/'b_universal/five'
sys.path.insert(0,str(FIVE))
from build import build,edit,reduced,angular_rings,diagram,pack,write_table,charge
import pins

def order(row):
    w=row['fans']
    c=sum(map(charge,w))
    return (-c, sum(map(len,w)), tuple(w))

def menu(t):
    stars=tuple(v for n in (3,4,5) for v in product((60,90,108,120),repeat=n)
                if 2*max(v)<sum(v)<360)
    rings=[r for kind,r in angular_rings('PRTAZ',stars) if reduced(kind,r)]
    domains,_=diagram(rings,128,0)
    rows=sorted(pack(domains),key=order)
    nr=len(rows)
    job=dict(inventory=dict(Z=2,P=10),histogram=(4,0,0),rows=rows,roots=nr)
    words,roots=write_table(t/'table',[job],128,128)
    assert len(roots)==nr
    print('menu',len(words),len(rows),nr,Counter(''.join(w[0] for w in r['fans']) for r in rows),flush=True)
    (t/'menu.json').write_text(json.dumps([words,[r['fans'] for r in roots],dict(stars=len(stars),raw=len(rings),retained=len(rows),roots=nr)]))

def prepare(t):
    t.mkdir(exist_ok=True,parents=True)
    menu(t)
    pins.write(t)
    build(t,False)
    edit(t/'parallel.cpp',[(' || (i < n) != (root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]])','')])
    edit(t/'worker.hpp',[('a.trapezoids < 1 || ','')])
    f=t/'flex.hpp'
    s=f.read_text()
    s=s[:s.index('bool canB(')] + s[s.index('int fuel;'):]
    s=s.replace('!canB(s,a,active)||','')
    i=s.index('    if(!network',s.index('bool filter('))
    s=s[:i]+'''    fuel=500;
    return trial(s,a,iv,allowed,60);
}
}
'''
    f.write_text(s)
    # A capped root has an explicitly incomplete line in the transcript.
    # No work stealing for bounded roots, so a cap describes a fixed DFS prefix.
    edit(t/'parallel.cpp',[
             ('    if (s.live)\n        visit(s);',
              '    if (node_cap && getenv("FIVE_FREE")) root_family=0;\n    if (s.live)\n        visit(s);'),
             ('if (pool->next > pool->last)','if (!node_cap && pool->next > pool->last)'),
             ('(budget == 0 && r.pending)','(budget == 0 && !node_cap && r.pending)')])
    edit(t/'worker.hpp',[('void visit(State &s) {','static const uint64_t node_cap = getenv("CAP") ? stoull(getenv("CAP")) : 0;\nvoid visit(State &s) {'),
             ('    s.live &= ~cut;\n    if (limit)', '    if(node_cap && nodes>=node_cap)cut=required[root_family];\n    s.live &= ~cut;\n    if (limit)')])
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-O3','-std=c++20','parallel.cpp','-o','search'],cwd=t,check=True)

if __name__=='__main__':prepare(Path(sys.argv[1]).resolve())
