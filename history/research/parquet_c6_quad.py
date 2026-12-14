"""Exact all-quadrivalent angular census of Pass 6.

Meet two paths of three spherical four-links at the opposite
hexagon edge. Every path is strictly decreasing in its input cosine on
its physical open interval. Adjacent mutually inverse links may be
cancelled after recording the full unreduced path domain.
"""
from collections import Counter
from functools import cache
from flint import ctx
from parquet_c20_belts import oriented_stars,closed_rings,representatives,dihedral_counts
from parquet_c8_quad import REAL,quad_domain
from parquet_sixty_44444_belts import end,reverse,step,compare
from parquet_z_4444_transfer_check import extremum
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

S=6
LABELS=(3,4,5,6)
def ring_list():
    fans=[f for f in oriented_stars(S,LABELS) if len(f)==3]
    assert all(set(f)<=set((3,4,5)) for f in fans)
    def match(a,b):
        l,h=quad_domain(S,a[::-1]);p,q=quad_domain(S,b)
        return REAL.lt(l,q) and REAL.lt(p,h)
    raw={a:tuple(b for b in fans if a[-1]==b[0]) for a in fans}
    adj={a:tuple(b for b in row if match(a,b)) for a,row in raw.items()}
    r=representatives(closed_rings(adj,S))
    local=dihedral_counts(adj,S)
    assert local['up_to_dihedral']==len(r)
    return dihedral_counts(raw,S),local,r

@cache
def domain(path):
    p=path[0]
    if len(path)==1:return end(p,0),end(p,1)
    tail=domain(path[1:])
    if tail is None:return
    back=reverse(p)
    lo=extremum(end(back,0),tail[0],True)
    hi=extremum(end(back,1),tail[1],False)
    if compare(lo,hi)<0:return step(back,hi),step(back,lo)

def reduce_path(path):
    stack=[]
    for c in path:
        if stack and stack[-1]==reverse(c):stack.pop()
        else:stack.append(c)
    return tuple(stack)

@cache
def trace(path,x):
    out=[x]
    for p in path:out.append(step(p,out[-1]))
    return tuple(out)

def paths_for(r,offset):
    cs=tuple((S,f) for f in r[offset:]+r[:offset])
    return cs[:3],tuple(reverse(c) for c in cs[3:][::-1])

def test(r,offset=0):
    paths=paths_for(r,offset)
    ds=[domain(p) for p in paths]
    if any(d is None for d in ds):return dict(status='empty',method='domain')
    lo=extremum(ds[0][0],ds[1][0],True)
    hi=extremum(ds[0][1],ds[1][1],False)
    if compare(lo,hi)>=0:return dict(status='empty',method='domain')
    paths=tuple(reduce_path(p) for p in paths)
    if paths[0]==paths[1]:return dict(status='interval',domain=(lo,hi))
    # Each unreduced path has three decreasing steps. An inverse
    # cancellation removes two, so each reduced path remains decreasing.
    (a,b),(c,d)=[(trace(p,hi)[-1],trace(p,lo)[-1]) for p in paths]
    if compare(b,c)<0 or compare(d,a)<0:
        return dict(status='empty',method='separated',images=((a,b),(c,d)))
    raise ArithmeticError('Overlapping ranges would require an additional fold test')

def run():
    raw,local,rings=ring_list()
    rows=[]
    for i,r in enumerate(rings,1):
        d=test(r)
        rows.append(dict(number=i,ring=r,offset=0,**d))
        print(i,d['status'],flush=True)
    out=dict(endpoint=raw,local=local,rings=rows,totals=Counter(q['status'] for q in rows))
    save(OUT/'parquet-c6-quad-angular.json.gz',out)
    print(out['totals'])
if __name__=='__main__':
    with ctx.workprec(192):run()
