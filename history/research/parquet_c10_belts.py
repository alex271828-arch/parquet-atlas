"""Pass 10. Enumerate strict local and cyclic folds before choosing side lengths."""
from collections import Counter
from functools import cache

from flint import ctx
from parquet_c20_belts import closed_rings, dihedral_counts, oriented_stars, representatives
from parquet_gj_angle_checks import c, s, fold_cosine
from parquet_hp_window import quad_domain, transfer
from parquet_mixed_chains import REAL
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

N = 10
LABELS = (3, 4, 5, 6, 8, 10)
M, D, Q = (3,4,3), (3,3,4), (3,3,3)
FANS = oriented_stars(N, LABELS)


@cache
def window(fan):
    if len(fan) == 2:
        x = fold_cosine(N, *fan)
        return x, x
    return quad_domain(N, fan)


def match(a,b):
    l,h = window(a[::-1])
    p,q = window(b)
    if l==h and p==q:
        return l==p
    return REAL.lt(l,q) and REAL.lt(p,h)


def advance(fan,x):
    l,h = window(fan)
    if len(fan)==2:
        return window(fan[::-1])[0] if x==l else None
    if REAL.lt(l,x) and REAL.lt(x,h):
        return transfer(N,fan,x)
    return None


def check(ring, offset, initial):
    x = initial
    for j in range(N):
        x = advance(ring[(offset+j)%N],x)
        if x is None:
            return False
    return x==initial


def cyclic(ring):
    for i,fan in enumerate(ring):
        if len(fan)==2:
            return check(ring,i,window(fan)[0])
    # An all-quadrivalent cycle is either entirely Q, or a cyclic tiling
    # by M and the pair D,reverse(D). M's symmetric input is in the strict
    # domain of D as well. Starting at a block boundary realizes any tiling.
    if ring[0]==Q:
        assert set(ring)=={Q}
        return check(ring,0,REAL(0))
    assert set(ring)<={M,D,D[::-1]}
    x = (REAL(1)/2-(1-c(N)).sqrt()-c(N)/2)/(s(N)*s(3))
    i = next(k for k,f in enumerate(ring) if f in (M,D))
    return check(ring,i,x)





def family(r):
    if set(r)=={Q}:
        return '333'
    if set(r)<={M,D,D[::-1]}:
        return 'M,D'
    if (3,10) in r or (6,4) in r:
        return '10,4 blocks' if not any(len(f)==3 for f in r) else '10,4 blocks with M,D'
    if (3,5) in r or (3,6) in r:
        return '5,3 blocks'
    return str(min(r))


def census():
    endpoint = {a:tuple(b for b in FANS if a[-1]==b[0] or {a[-1],b[0]}=={3,6}) for a in FANS}
    local = {a:tuple(b for b in row if match(a,b)) for a,row in endpoint.items()}
    labelled=closed_rings(local,N)
    rows=representatives(labelled)
    assert len(rows)==dihedral_counts(local,N)['up_to_dihedral']
    valid=[r for r in rows if cyclic(r)]
    return dict(seed=N, allowed_constant=LABELS, mixed=['Z','A'], corners=FANS,
                endpoint=dihedral_counts(endpoint,N), local=dihedral_counts(local,N),
                surviving=len(valid), by_family=dict(Counter(family(r) for r in valid)),
                belts=[dict(id=i,sectors=r,family=family(r)) for i,r in enumerate(valid,1)])


if __name__=='__main__':
    with ctx.workprec(192):
        data=census()
    save(OUT/'parquet-c10-belts.json',data)
    print(data['surviving'],data['by_family'])
