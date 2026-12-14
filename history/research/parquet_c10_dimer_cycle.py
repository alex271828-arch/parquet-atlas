"""Match the five horizontal rectangle-top edges for the unanchored all-D belt.

This cover treats triangular corner-only faces. Each intervening base panel
can independently be a triangle or a Z. Every rejection holds on a closed
interval; adjoining bins share endpoints. The corner-Z case is treated by
the isolated mixed-tip calculation.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
from typing import NamedTuple
import json

from flint import arb, ctx
from parquet_c10_belts import D, LABELS
from parquet_c10_dimer_rim import ends, groups, hi, lo, slab
from parquet_c10_dimer_far_tip import possible as pentagon_corner
from parquet_c10_quad_pentagon import second_corner
from parquet_c10_pent import ALLOWED as WORDS
from parquet_gj_angle_checks import c
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_mixed_chains import REAL
from parquet_octagon_33_rim import sector_menu
from parquet_z_3344_paired_anchors import save
from parquet_z_4444_continuous_cover import obligations
from parquet_z_trivalent_totals import OUT


ADJACENT = {(word[0],word[1]) for word in WORDS}
STATIONS = [(name,rim) for name,rim in groups() if name in ('TTT','TZT')]


class Tip(NamedTuple):
    left_neighbor: int
    left_sector: int
    left_fold: arb
    right_sector: int
    right_fold: arb
    right_neighbor: int


def menu(labels, folds):
    options = sector_menu(labels,folds)
    if options is None:
        return None
    return [p for p in options if p[0] in LABELS and p[2] in LABELS]


def tip_choices(station,hinges):
    labels,keys = station
    result = menu(labels,tuple(hinges[j] for j in keys))
    if result is None:
        return None
    choices = []
    for a,p,b,q,single in result:
        if single:
            ends = {(w[0],w[2]) for w in WORDS if w[1]==a}
        else:
            ends = product({x for x,y in ADJACENT if y==a},
                           {y for x,y in ADJACENT if x==b})
        choices.extend(Tip(l,a,p,b,q,r) for l,r in ends)
    return choices


def horizontal(hinge,label,fold,ceiling):
    # Follow the upper sector that is known from the preceding tip onto the
    # rectangle's top corner. The remaining side of the rectangle is horizontal.
    candidates = menu((4,3,label),(hinge,fold))
    if candidates is None:
        return None
    return [(a,p,'single' if one else 'split',False) for a,p,_,_,one in candidates if not p>ceiling]


def edge_match(left,right):
    if left is None or right is None:
        return True
    return any((a,b) in ADJACENT and x.overlaps(y) and not (f and g)
               for a,x,_,f in left for b,y,_,g in right)


def possible(i,n):
    first,last = Fraction(i,n),Fraction(i+1,n)
    h = slab(first,last)
    x,y = [a.union(b) for a,b in zip(ends(first),ends(last))]
    ceiling = -y
    _,_,crown = obligations(h)
    pentagon_open=None
    stations=[]
    # Apart from a sole upper C_n sector (at most 144°), only two sectors
    # (3,4) or (3,5) fit at a base-T apex or base-Z top end above two T's.
    # Their sum cannot exceed 168°.
    min_cos = ball(c(30))
    for name,rim in STATIONS:
        gap = 1-2*(arb(1)/4-3*h[1]/4)**2 if name=='TTT' else (3*h[1]-1)/4
        if gap<min_cos:
            continue
        if not all(crown(l,v,r) for l,v,r in zip(rim,rim[1:],rim[2:])):
            continue
        left = tip_choices(rim[1],h)
        right = left if name=='TTT' else tip_choices(rim[-2],h)
        if left is None or right is None:
            stations.append((None,None))
            continue
        if name=='TTT':
            matches = [(p,p) for p in left]
        else:
            matches = [(p,q) for p in left for q in right
                       if p.right_sector==q.left_neighbor and p.right_neighbor==q.left_sector
                       and p.right_fold.overlaps(q.left_fold)]
        for p,q in matches:
            l = horizontal(h[0],p.left_neighbor,p.left_fold,ceiling)
            r = horizontal(h[3],q.right_neighbor,q.right_fold,ceiling)
            if name=='TZT' and p.right_sector==q.left_sector==5:
                variants=second_corner(first,last)
                if variants is not None:
                    if l is not None and p.left_sector==3:
                        l=[e for e in l if (p.left_neighbor,e[2],e[0]) in variants]
                        if p.left_neighbor==6 and (6,'far-six-unchecked',3) not in variants:
                            l=[(a,v,mode,a==3 and mode=='single') for a,v,mode,_ in l]
                    if r is not None and q.right_sector==3:
                        r=[e for e in r if (q.right_neighbor,e[2],e[0]) in variants]
                        if q.right_neighbor==6 and (6,'far-six-unchecked',3) not in variants:
                            r=[(a,v,mode,a==3 and mode=='single') for a,v,mode,_ in r]
                if pentagon_open is None:
                    pentagon_open=pentagon_corner(x,y)
                if not pentagon_open:
                    if l is not None and p.left_neighbor==p.left_sector==3:
                        l=[entry for entry in l if entry[0]!=3]
                    if r is not None and q.right_neighbor==q.right_sector==3:
                        r=[entry for entry in r if entry[0]!=3]
            if l!=[] and r!=[]:
                stations.append((l,r))
    # Cyclic incidence of the five two-corner blocks. Deliberately allow
    # repeated stations and all mixtures of triangular/trapezoidal panels.
    edges=[{k for k,(b,_) in enumerate(stations) if edge_match(a,b)} for _,a in stations]
    for i,one in enumerate(edges):
        reached=one
        for _ in range(4):
            reached={j for k in reached for j in edges[k]}
        if i in reached:
            return True
    return False


def cover(job):
    i,n,max_n=job
    stack=[(i,n)]
    tested=0
    stopped=[]
    leaves=[]
    with ctx.workprec(160):
        while stack:
            i,n=stack.pop()
            tested+=1
            if not possible(i,n):
                leaves.append((i,n))
            elif n==max_n:
                stopped.append((i,n))
            else:
                stack.extend(((2*i,2*n),(2*i+1,2*n)))
    return leaves,stopped,tested


def census(max_n=131072,workers=4):
    starts=64
    if max_n<starts or max_n&(max_n-1):
        raise ValueError('Expected a power-of-two upper limit of at least 64.')
    left,right=boundary_transfer(10,D,lo),boundary_transfer(10,D,hi)
    assert REAL.lt(lo,hi) and REAL.lt(hi,0) and REAL.lt(right,left) and REAL.lt(left,0)
    assert 4*(1-right**2)==3*(1-hi**2)
    jobs=[(i,starts,max_n) for i in range(starts)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(cover,jobs))
    leaves=sorted(v for l,_,_ in rows for v in l)
    open_bins=sorted(v for _,s,_ in rows for v in s)
    verify_partition(leaves+open_bins)
    return dict(belt=2,triangular_corner_faces=10,variable_basal_panel='T or Z',
                closed_interval_exclusions=leaves,unresolved_boxes=open_bins,
                tested=sum(t for _,_,t in rows),maximum_subdivision=max_n)


def verify_partition(bins):
    segments=sorted((Fraction(i,n),Fraction(i+1,n)) for i,n in bins)
    end=Fraction(0)
    for a,b in segments:
        assert a==end and b>a
        end=b
    assert end==1


def check_leaf(pair):
    with ctx.workprec(160):
        return not possible(*pair)


def replay(workers=4):
    data=json.loads((OUT/'parquet-c10-dimer-cycle.json').read_text())
    leaves=data['closed_interval_exclusions']
    assert not data['unresolved_boxes']
    verify_partition(leaves)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        assert all(pool.map(check_leaf,leaves,chunksize=6))
    return len(leaves)


if __name__=='__main__':
    import sys
    from time import monotonic
    if not __debug__:
        raise RuntimeError('Enable Python assertions to check the interval certificate.')
    if sys.argv[1:2]==['--replay']:
        print(replay(int(sys.argv[2]) if len(sys.argv)>2 else 4),'certified intervals')
        raise SystemExit
    size=int(sys.argv[1]) if len(sys.argv)>1 else 131072
    t=monotonic()
    result=census(size)
    save(OUT/'parquet-c10-dimer-cycle.json',result)
    print(result['tested'],'intervals',len(result['unresolved_boxes']),'open;',monotonic()-t,'seconds')
