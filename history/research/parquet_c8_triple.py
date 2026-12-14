"""Isolate the complete fold domain of the all-(3,3,3) octagon belt.

The four-ray end determinants use the same local T/Z configurations as
the decagon. The central Gram determinant now has entry -sqrt(2)/2.
Its product with the other real conjugate is rational, before eliminating
the adjacent fold. Squaring can only add roots; all predicates on a root
are tested using the strict physical octagonal link.
"""
from collections import Counter
from functools import partial
from itertools import product
from flint import ctx, fmpz_poly
from parquet_c16_direct_caps import pivot
from parquet_c20_collar import code
from parquet_gj_angle_checks import c, s
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer, quad_domain
from parquet_layer_links import fold_id, angle
from parquet_mixed_chains import REAL
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_44444_intervals import transfer as itrf
from parquet_sixty_q27_flexible_roots import (PAIRS, gram, u, v, half, end, rel, factors, norm,
    symbolic_gap, single_polynomial, compatible)
from parquet_sixty_q27_flexible_crowns import local_ends, far_sixes
from parquet_sixty_single_quad_completion import _frames
from parquet_z_3344_paired_anchors import save
from parquet_z_skew_closures import traverse
from parquet_z_trivalent_totals import OUT

N=8
Q=(3,3,3)
T=Q
Z=(3,3,6,6)
BASE=(N,)*N
LABELS=(3,4,5,6,8)
WORDS={(n,)*n for n in LABELS}|{w[k:]+w[:k] for w in (Z,(3,6,3,6)) for k in range(4)}

def polynomials(n=N, labels_allowed=LABELS):
    def central(t):
        return gram(half,half-v,t,half,half-u,half)
    if n == 6:
        h=central(-half)
    elif n == 8:
        z=central(0)
        lin=(central(1)-central(-1))*half
        h=(z+(central(1)+central(-1)-2*z)*half*half)**2-lin**2*half
    else:
        raise ValueError(n)
    polys=set()
    pairs=list(product(('T','Z'),PAIRS))
    for (t,(a,b)),(q,(i,j)) in product(pairs,repeat=2):
        if b!=j:continue
        eq=end(t,0,a,b).resultant(end(q,1,i,j),'k')%rel
        polys.update(factors(norm(eq.resultant(h,'v')%rel)))
    for kind in ('T','Z'):
        for a,b in product((3,6),repeat=2):
            labels=(a,3,b) if kind=='T' else (a,6)
            free=2-sum(map(angle,labels))
            for q in (0,*(k for k in labels_allowed if angle(k)<free)):
                f=single_polynomial(q,symbolic_gap(kind,a,b,u))
                polys.update(factors(f))
                g=single_polynomial(q,symbolic_gap(kind,a,b,v))
                polys.update(factors(g.resultant(h,'v')))
    return polys

def isolate(n=N, labels_allowed=LABELS):
    mid=(1-c(n))/2; slope=s(n)*s(3); bound=ball(-c(n))
    lo,hi=quad_domain(n,Q)
    assert lo==-hi and (mid+c(n))/slope==hi and (mid-1)/slope==lo
    pols=polynomials(n,labels_allowed)
    checked=0
    possible=[]
    for co in sorted(pols):
        for root,_ in fmpz_poly(list(co)).complex_roots():
            if not root.imag.is_zero():continue
            z=root.real
            if z<bound or z>1:continue
            if z.overlaps(bound) or z.contains(1):
                assert co in (((-1,0,2) if n==8 else (-1,2)),(-1,1))
                continue
            checked+=1
            x=(ball(mid)-z)/ball(slope)
            y=itrf(n,Q,(x,(1-x*x).sqrt()))[0]
            other=ball(mid)-ball(slope)*y
            g,h=(1-4*z)/3,(1-4*other)/3
            far=[sorted(q for q in far_sixes(t) if q[-1] in (0,*labels_allowed)) for t in (g,h)]
            pairs={(a,p,b,q) for a,p,i in local_ends(g) for b,q,j in local_ends(h)
                    if set(p+q)<=set(labels_allowed) and compatible(p[-1],q[-1]) and i.overlaps(j)}
            if pairs or any(far):
                possible.append(dict(poly=co,u=float(z),v=float(other),pairs=sorted(pairs),far=far))
    return dict(polynomials=len(pols),physical_isolants=checked,local=sorted(possible,key=lambda r:r['u']))

if __name__=='__main__':
    with ctx.workprec(256):
        data=isolate()
    save(OUT/'parquet-c8-triple-folds.json',data)
    for r in data['local']:
        print(r['u'],r['v'],len(r['pairs']),r['pairs'][:3],r['far'])
    print(data['physical_isolants'])
