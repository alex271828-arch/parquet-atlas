"""Independent follow-up of the high-vertex, rectangle-free inventories."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
from stratified_timing import growth

def tail(group):
    v,p,t,r,u=group
    return v>=40 and r==0


def plan():
    cells=defaultdict(list)
    for v,(t,r,a,z,p) in growth.g.inventories():
        group=(v,p,t,r,a+z)
        if z==2 and tail(group):
            cells[v,p].append(group)
    rows=[]
    for key,groups in sorted(cells.items()):
        n=(len(groups)+3)//4
        priority=lambda g:hashlib.sha256(f'blind-r0-1 {g}'.encode('ascii')).digest()
        for g in sorted(groups,key=priority)[:n]:
            rows.append(dict(group=list(g),id='g'+'-'.join(map(str,g)),N=len(groups),n=n))
    return rows

if __name__=='__main__':
    rows=plan()
    print(len(rows),round(sum(r['N']/r['n'] for r in rows)))
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=1)+'\n')
