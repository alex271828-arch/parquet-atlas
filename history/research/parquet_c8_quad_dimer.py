"""Outward-rounded fold/rim compatibility of the eight-sided all-dimer belt."""
from functools import cache
from fractions import Fraction as F
from flint import arb,ctx
from parquet_c8_quad import LABELS,D,WORDS,domain
from parquet_c10_dimer_cycle import Tip
from parquet_c8_quad_opposite import test_end,ttt_spoke,equilateral_spoke
from parquet_c8_quad_tzt import tztest,FarTriangle
from parquet_c10_dimer_rim import groups
from parquet_hp_outer import ball,spokes as interval_spokes
from parquet_hp_window import boundary_transfer
from parquet_octagon_33_rim import sector_menu
from parquet_z_4444_continuous_cover import obligations
from parquet_gj_angle_checks import c
from itertools import product
lo,hi=domain(D)
STATIONS=[(name,r) for name,r in groups() if name in ('TTT','TZT')]
ADJACENT={(w[0],w[1]) for w in WORDS}
@cache
def ends(t):
    x=lo+(hi-lo)*t.numerator/t.denominator
    return ball(x),ball(boundary_transfer(8,D,x))
def menu(l,f):
    m=sector_menu(l,f)
    return None if m is None else [p for p in m if p[0] in LABELS and p[2] in LABELS]
def tip_choices(v,hs):
    ls,ks=v
    choices=menu(ls,tuple(hs[j] for j in ks))
    if choices is None:return None
    result=[]
    for a,p,b,q,sg in choices:
        ends={(w[0],w[2]) for w in WORDS if w[1]==a} if sg else product({x for x,y in ADJACENT if y==a},{y for x,y in ADJACENT if x==b})
        result.extend(Tip(l,a,p,b,q,r) for l,r in ends)
    return result
def horizontal(hinge,lab,fold,ceiling):
    m=menu((4,3,lab),(hinge,fold))
    if m is None:return None
    return [(a,p,'one' if one else 'two') for a,p,_,_,one in m if not p>ceiling]
def edge_match(l,r):
    return l is None or r is None or any(
        (p[0],q[0]) in ADJACENT and p[1].overlaps(q[1])
        and not (isinstance(p,FarTriangle) and isinstance(q,FarTriangle))
        for p in l for q in r)
def options(i,n,details=False):
    x,y=[a.union(b) for a,b in zip(ends(F(i,n)),ends(F(i+1,n)))]
    h,r=interval_spokes(8,D,x,y)
    hs=r,h,h,r
    _,_,crown=obligations(hs)
    ceiling=-y
    result=[]
    for name,rim in STATIONS:
        gap=1-2*(arb(1)/4-3*h/4)**2 if name=="TTT" else (3*h-1)/4
        if gap<ball(c(30)):continue
        if not all(crown(l,v,r) for l,v,r in zip(rim,rim[1:],rim[2:])):continue
        left=tip_choices(rim[1],hs)
        right=left if name=='TTT' else tip_choices(rim[-2],hs)
        if left is None or right is None:result.append((name,None,None,None,None));continue
        pairs=[(p,p) for p in left] if name=='TTT' else ((p,q) for p in left for q in right
                 if p.right_sector==q.left_neighbor and p.right_neighbor==q.left_sector and p.right_fold.overlaps(q.left_fold))
        for p,q in pairs:
            l=horizontal(hs[0],p.left_neighbor,p.left_fold,ceiling)
            r=horizontal(hs[3],q.right_neighbor,q.right_fold,ceiling)
            if l and r:
                l=test_end(rim[1],hs,p,l,False)
                r=test_end(rim[-2],hs,q,r,True)
            if name=="TZT" and l and r:
                l,r=tztest(x,y,p,q,l,r)
            if (name=="TTT" and p.left_sector==p.right_sector==p.left_neighbor==p.right_neighbor==3
                    and not gap.overlaps(ball(c(3)))
                    and l and r and all(a==3 and mode=="two" for a,_,mode in l+r)
                    and not equilateral_spoke(x,y)):
                continue
            if l!=[] and r!=[] and (name!="TTT" or ttt_spoke(rim[1],hs,p,l,r)):
                result.append((name,p,q,l,r))
    edges=[{j for j,(_,_,_,b,_) in enumerate(result) if edge_match(a,b)} for _,_,_,_,a in result]
    valid=[]
    for i,one in enumerate(edges):
        reaches=one
        for j in range(3):reaches={b for a in reaches for b in edges[a]}
        if i in reaches:valid.append(i)
    if valid and not (1-2*(arb(1)/4-3*h/4)**2).overlaps(ball(c(3))) and all(
        name=='TTT' and pp is not None
        and pp.left_neighbor==pp.left_sector==pp.right_neighbor==pp.right_sector==3
        and ll and rr and all(a==3 and mode=='two' for a,_,mode in ll+rr)
        for name,pp,_,ll,rr in [result[i] for i in valid]
    ) and not equilateral_spoke(x,y,allow_paired_pentagons=False):
        valid=[]
    if not details:return [(result[i][0]) for i in valid]
    return [result[i] for i in valid]
def cover_job(job):
    i,n,maximum=job
    leaves=[];unresolved=[]
    stack=[(i,n)]
    with ctx.workprec(160):
        while stack:
            i,n=stack.pop()
            if not options(i,n):
                leaves.append((i,n))
            elif n==maximum:
                unresolved.append((i,n))
            else:
                stack.extend(((2*i,2*n),(2*i+1,2*n)))
    return leaves,unresolved

def certificate(workers=4,maximum=1<<19):
    from concurrent.futures import ProcessPoolExecutor
    from parquet_c10_dimer_cycle import verify_partition
    from parquet_z_3344_paired_anchors import save
    from parquet_z_trivalent_totals import OUT
    if maximum<64 or maximum&(maximum-1):
        raise ValueError('maximum must be a power of two, at least 64')
    jobs=[(i,64,maximum) for i in range(64)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(cover_job,jobs))
    closed=sorted(j for row,_ in rows for j in row)
    pending=sorted(j for _,row in rows for j in row)
    verify_partition(closed+pending)
    individually=[]
    if maximum==524288:
        from parquet_c8_quad_certificate import resolved_boxes
        proof=resolved_boxes()
        individually=sorted(map(tuple,proof['fixed']+proof['common_pin']))
        assert individually==pending
        pending=[]
    save(OUT/'parquet-c8-quad-dimer-cycle.json.gz',dict(
        excluded=closed,individual=individually,unresolved=pending,limit=maximum))
    return dict(interval_exclusions=len(closed),individual=len(individually),unresolved=len(pending))

def verify_leaf(box):
    with ctx.workprec(160):
        return not options(*box)

def replay(workers=4):
    from concurrent.futures import ProcessPoolExecutor
    from parquet_c10_dimer_cycle import verify_partition
    from parquet_z_3344_paired_anchors import load
    from parquet_z_trivalent_totals import OUT
    row=load(OUT/'parquet-c8-quad-dimer-cycle.json.gz')
    assert not row['unresolved']
    from parquet_c8_quad_certificate import resolved_boxes
    proof=resolved_boxes()
    assert sorted(proof['fixed']+proof['common_pin'])==sorted(row['individual'])
    verify_partition(row['excluded']+row['individual'])
    with ProcessPoolExecutor(max_workers=workers) as pool:
        assert all(pool.map(verify_leaf,row['excluded'],chunksize=8))
    return len(row['excluded'])+len(row['individual'])

if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    if sys.argv[1:2]==['--replay']:
        print(replay(int(sys.argv[2]) if len(sys.argv)>2 else 4),'verified boxes')
    else:
        print(certificate(*(map(int,sys.argv[1:]))))
