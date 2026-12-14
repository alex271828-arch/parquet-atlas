"""Propagate fold-supported opposite edges for all face budgets on the palette at once."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
import json
from pathlib import Path
from time import monotonic

from collars import CollarTable, _corner_totals, _STRIDE, canonical_edge, right, left
from face_budgets import inventories
from global_collar_cost import menu_class
from global_collar_menu import prepared


def mask_for(jobs,predicate):
    out=bytearray((len(jobs)+7)//8)
    for i,(v,t,r,u,p) in enumerate(jobs):
        if predicate(v,t,r,u,p):out[i//8]|=1<<(i%8)
    return int.from_bytes(out,'little')


def solve_class(jobs,bins,folder):
    v,t,r,u,p=jobs[0]
    tab=CollarTable(dict(T=t,R=r,A=u-2,Z=2,P=p))
    full,features=prepared(tuple(sorted(tab.inventory)),tab.stars,bins,str(folder))
    @cache
    def neighborhood(near):
        mp,mr,mu,mtu=near
        return mask_for(jobs,lambda v,t,r,u,p:mp<=p and mr<=r and mu<=u and mtu<=t+u)
    @cache
    def vertex_angles(n,inc):
        a=dict(zip(tab.corners,inc))
        j=a.get(108,0);rr=a.get(90,0);b=a.get(120,0)
        h=(360*n-sum(x*y for x,y in a.items())-12*j)//30
        def admit(v,t,r,u,p):
            if 4*r<rr or 2*u<b:return False
            allowed=_corner_totals(v-n,5*p-j,24-2*p-h,min(3,p))
            return bool((allowed>>((4*r-rr)*_STRIDE+2*u-b))&1)
        return mask_for(jobs,admit)
    rings=[];alive=[]
    for (near,n,inc),choices in features.items():
        eligible=neighborhood(near)
        if not eligible:continue
        surviving=[r for r in choices if r in full]
        if not surviving:continue
        eligible&=vertex_angles(n,inc)
        if eligible:
            rings.extend(surviving);alive.extend([eligible]*len(surviving))
    # Same sector order and cell masks as the individual-inventory edge test.
    supply=defaultdict(list);opposite=[];kinds=defaultdict(list)
    for i,r in enumerate(rings):
        k='P' if len(r)==5 else 'T' if len(r)==3 else ('R' if r[0][0]==90 else ('A' if r[0][0]==r[2][0] else 'Z'))
        kinds[k].append(i)
        path=[]
        for q,y in enumerate(r):
            x=r[q-1];bins=full[r][q]
            supply[canonical_edge(x,y)].append((i,bins))
            path.append((canonical_edge(right(y),left(x)),bins))
        opposite.append(path)
    def union(indices):
        bits=0
        for i in indices:bits|=alive[i]
        return bits
    universe=(1<<len(jobs))-1
    live=universe;changes=True
    flags={flag for path in opposite for flag in path}
    sources={flag:sorted({i for i,bits in supply[flag[0]] if bits&flag[1]}) for flag in flags}
    trace=[]
    while changes:
        changes=False
        for k in tab.inventory:
            if k!='A':live&=union(kinds[k])
        for i in range(len(alive)):
            nxt=alive[i]&live
            if nxt!=alive[i]:changes=True;alive[i]=nxt
        reach={flag:union(indices) for flag,indices in sources.items()}
        for i,path in enumerate(opposite):
            mask=alive[i]
            for flag in path:mask&=reach[flag]
            if mask!=alive[i]:changes=True;alive[i]=mask
        trace.append(live.bit_count())
    return [j for i,j in enumerate(jobs) if not (live>>i)&1],trace


def run(folder,out,bins,max_classes):
    start=monotonic();by=defaultdict(list)
    for v,b in inventories():
        t,r,a,z,p=b
        if z==2:by[menu_class(b)].append((v,t,r,a+z,p))
    missing=[];seen=0;logs=[]
    for jobs in sorted(by.values(),key=len,reverse=True)[:max_classes]:
        removed,trace=solve_class(jobs,bins,folder)
        seen+=len(jobs);missing.extend(removed);logs.append((len(jobs),trace))
        print('table',len(logs),'groups',seen,'excluded',len(missing),'seconds',round(monotonic()-start,2),flush=True)
        if out:out.write_text(json.dumps(dict(groups_tested=seen,coverage_complete=seen==sum(map(len,by.values())),
                                            excluded=len(missing),remaining=seen-len(missing),
                                            excluded_groups=sorted((v,p,t,r,u) for v,t,r,u,p in missing),
                                            fold_bins=bins,seconds=round(monotonic()-start,2)),
                                         separators=(',',':'))+'\n')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path);p.add_argument('output',type=Path);p.add_argument('--bins',type=int,default=32)
    p.add_argument('--max-classes',type=int)
    a=p.parse_args();run(a.cache,a.output,a.bins,a.max_classes)
