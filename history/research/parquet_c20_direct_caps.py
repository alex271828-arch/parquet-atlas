"""Enumerate closed decagon caps from their trivalent angular belts and the pass face budget."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import product

from flint import ctx

from parquet_gj_angle_checks import fold_cosine
from parquet_layer_links import fold_id
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode, Invalid
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_completion import _frames
from parquet_sixty_single_quad_lazy import CATALOGUE
from parquet_z_3344_paired_anchors import save
from parquet_z_planar_closures import WORDS
from parquet_z_skew_closures import smallest_menu
from parquet_z_trivalent_totals import OUT
from parquet_c20_collar import code, cut_antiprism, verify_geometry

BASE=(10,)*10


def bracelets():
    def key(bits):
        return min(tuple(bits[(i+s*j)%5] for j in range(5)) for i in range(5) for s in (-1,1))
    return sorted({key(v) for v in product(range(2),repeat=5)})


@cache
def frames(k):
    states=((k,3),(3,k))*5
    cosines=(fold_cosine(10,3,k),fold_cosine(10,k,3))*5
    return _frames(states,tuple(map(fold_id,cosines)),BASE)


def initial(k,bits):
    thin = sorted(w for w in WORDS if w[:2]==(3,3))
    assert thin==[(3,3,3),(3,3,6,6)] and [w for w in WORDS if w[:2]==(k,k)]==[(k,)*k]
    panels=tuple(w for bit in bits for w in (thin[bit],(k,)*k))
    layer=dict(edge_words=panels,corner_words=((),)*10)
    return encode(first_disk(layer,frames(k),BASE))


def search(start,reverse):
    stack,seen,counts=[start],{},Counter()
    while stack:
        facets=stack.pop()
        counts['visited']+=1
        try:
            skin=IntervalSurface(facets)
        except Invalid:
            counts['invalid']+=1
            continue
        if not skin.starts:
            assert len(skin.rays)-len(skin.halfedges)//2+len(facets)==2
            faces=[(f.ring,f.word) for f in facets]
            assert faces[0][1]==BASE
            rooted=code([(faces[0][0],(110,)*10),*faces[1:]])
            seen.setdefault(rooted,facets)
            counts['terminals']+=1
            continue
        pivot=smallest_menu(skin,reverse)
        if pivot is None:
            counts['free']+=1
            continue
        edge,menu=pivot
        if not menu:
            counts['empty']+=1
        stack.extend(skin.advance(edge,option) for option in menu)
    return seen,dict(counts)


def worker(job):
    k,bits=job
    with ctx.workprec(192):
        start=initial(k,bits)
        terminals,forward=search(start,False)
        check,backward=search(start,True)
        assert terminals.keys()==check.keys()
        realized={}
        infeasible={}
        for root,facets in sorted(terminals.items()):
            metric=certify_realization(facets)
            if metric['status']=='realized':
                faces=[(f.ring,f.word) for f in facets]
                cap,rim=faces[1:],faces[0][0]
                augmented=cut_antiprism(cap,rim)
                closed=code(augmented)
                geometry=verify_geometry(metric,cap,rim,augmented)
                realized[root]=dict(closed=closed,faces=faces,vertices=metric['vertices'],
                                    geometry=geometry)
            elif metric['status']=='infeasible':
                infeasible[root]=metric
            else:
                raise ValueError(metric['reason'])
        return dict(pair=[3,k],first_layer=''.join('Z' if b else 'T' for b in bits),
                    forward=forward,backward=backward,realized=realized,infeasible=infeasible)


def run(workers=4):
    ordinary=(3,4,5,6,8,10,12,16,20)
    mixed=((3,3,6,6),(3,6,3,6))
    expected={(k,)*k for k in ordinary}
    expected.update(w[i:]+w[:i] for w in mixed for i in range(4))
    assert WORDS==expected
    assert all(w in CATALOGUE.corner_words(w[0]) for w in expected)
    assert len(bracelets())==8
    jobs=[(k,bs) for k in (4,5) for bs in bracelets()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=list(pool.map(worker,jobs))
    counts = {k:len({x['closed'] for r in rows if r['pair'][1]==k
                     for x in r['realized'].values()}) for k in (4,5)}
    assert len(rows)==16 and all(not r[h].get('free') for r in rows for h in ('forward','backward'))
    marked=[k for r in rows for k in r['realized']]
    distinct={v['closed'] for r in rows for v in r['realized'].values()}
    assert len(marked)==len(set(marked))==len(distinct)==sum(counts.values())
    return dict(counts=counts,distinct_closed_types=len(distinct),complete=True,
                face_budget=dict(ordinary=ordinary,mixed=mixed), first_layer_orbits=len(rows),
                nodes={h:sum(r[h]['visited'] for r in rows) for h in ('forward','backward')},
                rows=rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Exact certificate verification requires assertions.')
    result=run()
    save(OUT/'parquet-c20-direct-caps.json',result)
    print(result['counts'],result['complete'])
