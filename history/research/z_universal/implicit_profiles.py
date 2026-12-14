"""Sew full-star collars while leaving the individual star multiplicities free.

Each complete sphere has exactly one vertex degree histogram. Its corners
of degree d consume d*n_d slots. Entire cyclic stars still have to agree
when facets meet along a side. In grouped mode the angle marks remain on
every quadrangle and only the common count of A and Z is prescribed.
"""
from collections import Counter
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import subprocess

from collar_inventory import face_type, role, vertex_type
from collar_search import output_map, register_surface
from eight_tiles import write_table
from eight_collars_balance import canonical_edge, left, right


def degree_histograms(v, darts):
    excess = darts - 3*v
    for n5 in range(max(0,excess-v), excess//2+1):
        n4 = excess - 2*n5
        yield (v-n4-n5, n4, n5)


@lru_cache(None)
def charge(word):
    angles={'3':60,'4':90,'5':108,'6':120}
    return (360-sum(angles[c] for c in word)-12*word.count('5'))//30


def charged_menus(rows,p,limit=64):
    """Refine by positive residual curvature only when its entire menu is small.

    Each star has nonnegative charge h=(defect_degrees-12*j)/30, where j
    counts pentagons at the vertex. The total charge is 24-2p.
    """
    total=24-2*p
    stars=sorted({vertex_type(w) for r in rows for w in r['fans'] if 0<charge(w)<=total})
    counts=[1]+[0]*total
    for w in stars:
        for k in range(charge(w),total+1):
            counts[k]=min(limit+1,counts[k]+counts[k-charge(w)])
    if not counts[total]:
        return []
    if counts[total]>limit:
        return [None]
    @lru_cache(None)
    def possible(i,left):
        if not left:
            return True
        if i==len(stars):
            return False
        h=charge(stars[i])
        return possible(i+1,left) or (left>=h and possible(i,left-h))

    def generate(i,left,used):
        if not left:
            yield dict(used)
        elif i<len(stars):
            w=stars[i]
            for n in range(left//charge(w)+1):
                remaining=left-n*charge(w)
                if possible(i+1,remaining):
                    yield from generate(i+1,remaining,used+([(w,n)] if n else []))
    return list(generate(0,total,[]))


def sector_class(word,charged):
    return role(word) if charged is not None and charge(word) else len(word)


def slots_for(histogram,charged):
    limits={d:d*n for d,n in enumerate(histogram,3)}
    if charged is not None:
        for w,n in charged.items():
            limits[len(w)]-=len(w)*n
            for j in range(len(w)):
                slot=role(w[j:]+w[:j])
                limits[slot]=limits.get(slot,0)+n
    return limits


def prepare(rows, histogram, inventory, grouped, charged):
    kind_of = lambda r: face_type(r['fans'])
    def budget_kind(k):
        return 'Q' if grouped and k in ('A','Z') else k
    facelimit = Counter()
    for k,n in inventory.items():
        if n:
            facelimit[budget_kind(k)] += n
    def possible(row):
        if budget_kind(kind_of(row)) not in facelimit:
            return False
        sectors=Counter(len(w) for w in row['fans'])
        if any(n>histogram[d-3] for d,n in sectors.items()):
            return False
        if charged is not None:
            seen=Counter(vertex_type(w) for w in row['fans'] if charge(w))
            if any(n>charged.get(w,0) for w,n in seen.items()):
                return False
            seen=Counter(len(w) for w in row['fans'] if not charge(w))
            if any(d*n>limits[d] for d,n in seen.items()):
                return False
        return True
    limits=slots_for(histogram,charged)
    rows = [r for r in rows if possible(r)]
    # Every side requires one compatible incidence at both endpoints.
    entries = []
    for row in rows:
        fans=row['fans']
        entries.append([(canonical_edge(fans[i-1],w),canonical_edge(right(w),left(fans[i-1])),m)
                        for i,(w,m) in enumerate(zip(fans,row['edge_cells']))])
    ids=list(range(len(rows)))
    while ids:
        supply={}
        for i in ids:
            for own,_,mask in entries[i]:
                supply[own] = supply.get(own,0)|mask
        new=[i for i in ids if all(mask & supply.get(want,0) for _,want,mask in entries[i])]
        if ids==new:
            break
        ids=new
    rows=[rows[i] for i in ids]
    kinds=[budget_kind(kind_of(r)) for r in rows]
    # Every requested degree and every requested face kind supplies a root.
    menus=[[i for i,r in enumerate(rows) if any(sector_class(w,charged)==s for w in r['fans'])]
           for s,n in limits.items() if n]
    menus += [[i for i,k in enumerate(kinds) if k==kind] for kind in facelimit]
    if grouped:
        menus.append([i for i,r in enumerate(rows) if kind_of(r)=='Z'])
    root=min(menus,key=len)
    first=set(root)
    order=root+[i for i in range(len(rows)) if i not in first]
    return [rows[i] for i in order],[kinds[i] for i in order],facelimit,len(root)


def run_histogram(job):
    rows, hist, inv, grouped, charged, binary, node_limit, deadline = job
    hist=tuple(hist)
    state=dict(histogram=hist,charged=charged,exhausted=False,nodes=0,roots=0,completed_roots=0,rooted=0,surfaces=[])
    if deadline is not None and monotonic()>=deadline:
        return dict(state,reason='time limit before degree histogram')
    rows,kinds,facelimit,root_count=prepare(rows,hist,inv,grouped,charged)
    state.update(roots=root_count,eligible_collars=len(rows))
    if root_count==0:
        return dict(state,exhausted=True)
    words=sorted({w[i:]+w[:i] for row in rows for s in row['fans']
                  for w in (s,s[0]+s[:0:-1]) for i in range(len(w))})
    facets=sorted(facelimit)
    slots=slots_for(hist,charged)
    number={s:i for i,s in enumerate(slots)}
    limits=list(slots.values())+[facelimit[k] for k in facets]
    with TemporaryDirectory() as folder:
        dest=Path(folder)
        write_table(rows,dest/'table')
        (dest/'slots').write_text(' '.join(map(str,[len(limits),*limits,
            *(number[sector_class(w,charged)] for w in words),*(len(slots)+facets.index(k) for k in kinds)]))+'\n')
        limit_time=None if deadline is None else deadline-monotonic()
        if limit_time is not None and limit_time<=0:
            return dict(state,reason='time limit preparing degree histogram')
        command=[binary,dest/'table',str(inv.get('P',0)),str(inv.get('T',0)),'0',str(node_limit),
                 dest/'maps',str(root_count-1),'-',str(sum(hist)),dest/'slots']
        try:
            proc=subprocess.run(command,capture_output=True,text=True,check=True,timeout=limit_time)
        except subprocess.TimeoutExpired:
            return dict(state,reason='time limit sewing degree histogram')
        stats=[s.split() for s in proc.stdout.splitlines()]
        if [int(c[0]) for c in stats]!=list(range(root_count)):
            raise RuntimeError('incomplete list of root reports from the gluer')
        state.update(exhausted=all(int(c[3]) for c in stats),nodes=sum(int(c[1]) for c in stats),
                     completed_roots=sum(int(c[3]) for c in stats),rooted=sum(int(c[2]) for c in stats))
        if not state['exhausted']:
            state['reason']='gluing node limit'
        maps={}
        with (dest/'maps').open() as stream:
            for line in stream:
                surface=[]
                for face in line.split():
                    darts=[tuple(map(int,tag.split('/'))) for tag in face.split(',')]
                    surface.append(([v for v,_ in darts], [int(words[i][0]) for _,i in darts]))
                result=output_map(surface)
                if sum(f['type']=='Z' for f in result['faces'])<2:
                    continue
                register_surface(maps,result)
        state['surfaces']=list(maps.values())
    return state


def assemble(rows,inventory,workers,node_limit,*,binary,pool=None,deadline=None,
             grouped_obliques=False,detailed=False):
    darts=sum({'P':5,'A':4,'Z':4,'R':4,'T':3}[k]*n for k,n in inventory.items())
    v=2+darts//2-sum(inventory.values())
    histograms=list(degree_histograms(v,darts))
    charges=charged_menus(rows,inventory.get('P',0))
    args=[(rows,hist,inventory,grouped_obliques,charged,binary,node_limit,deadline)
          for hist in histograms for charged in charges if min(slots_for(hist,charged).values())>=0]
    totals=Counter();cases=[];maps={};exhausted=True;reasons=set()
    owned=ProcessPoolExecutor(workers) if pool is None and workers>1 and len(args)>1 else None
    execution=pool if pool is not None else owned
    try:
        tasks=execution.map(run_histogram,args) if execution is not None else map(run_histogram,args)
        for result in tasks:
            for surf in result.pop('surfaces'):
                register_surface(maps,surf)
            for k in ('nodes','roots','completed_roots','rooted'):
                totals[k]+=result[k]
            exhausted &= result['exhausted']
            if 'reason' in result:reasons.add(result['reason'])
            if detailed:cases.append(result)
    finally:
        if owned is not None:owned.shutdown()
    result=dict(exhausted=exhausted,degree_histograms=len(histograms),charged_partitions=len(args),**totals,surfaces=[maps[k] for k in sorted(maps)])
    if detailed:result['cases']=cases
    if reasons:result['reason']=', '.join(sorted(reasons))
    return result
