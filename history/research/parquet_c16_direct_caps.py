"""Enumerate the attachable caps of a trivalent Pass 16 equiangular collar."""
from functools import cache, partial
from itertools import product

from flint import ctx
from parquet_c20_collar import code, cut_antiprism, verify_geometry
from parquet_gj_angle_checks import fold_cosine
from parquet_layer_links import fold_id
from parquet_mixed_chains import REAL
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_completion import _frames
from parquet_sixty_single_quad_lazy import angular_menu, candidate
from parquet_z_3344_paired_anchors import save
from parquet_z_skew_closures import traverse
from parquet_z_trivalent_totals import OUT


ORDINARY = (3, 4, 5, 6, 8, 10, 12, 16)
MIXED = ((3, 3, 6, 6), (3, 6, 3, 6))
WORDS = {(n,)*n for n in ORDINARY} | {
    w[j:] + w[:j] for w in MIXED for j in range(len(w))}
BASE = (8,)*8


def bracelets(size=4):
    """The alternating 3-panel positions are acted on by the size-gon symmetries."""
    def representative(word):
        return min(tuple(word[(i+sign*j)%size] for j in range(size))
                   for i in range(size) for sign in (-1, 1))
    return sorted({representative(w) for w in product('TZ', repeat=size)})


@cache
def frames(k, size=8):
    stars = ((k, 3), (3, k))*(size//2)
    folds = (fold_cosine(size, 3, k), fold_cosine(size, k, 3))*(size//2)
    return _frames(stars, tuple(map(fold_id, folds)), (size,)*size)


def first_layer(letters, k):
    options = sorted(w for w in WORDS if w[:2]==(3, 3))
    assert options == [(3, 3, 3), (3, 3, 6, 6)]
    panels = dict(zip('TZ',options))
    assert [w for w in WORDS if w[:2]==(k,k)] == [(k,)*k]
    edge_words = tuple(p for letter in letters for p in (panels[letter], (k,)*k))
    size = len(edge_words)
    return encode(first_disk(dict(edge_words=edge_words,corner_words=((),)*size),
                             frames(k,size),(size,)*size))


def pivot(skin, reverse, *, words=WORDS):
    best = None
    for edge in (reversed(skin.starts) if reverse else skin.starts):
        raw = angular_menu(skin.starts[edge], skin.ends[edge])
        if raw is None:
            continue
        options = tuple(option for fold,word in raw if word in words
                        if (option := candidate(skin,edge,fold,word)) is not None)
        if best is None or len(options)<len(best[1]):
            best = edge, options
            if not options:
                break
    return best


def allowed_marks(faces, k, size=8):
    incident = {v:[] for ring,_ in faces for v in ring}
    for j,(r,w) in enumerate(faces):
        for v,a in zip(r,w):
            incident[v].append((j,a))
    for j,(r,w) in enumerate(faces):
        if w==(size,)*size and all(sorted(a for h,a in incident[v] if h!=j)==[3,k] for v in r):
            yield j


def census(size=8, ordinary=ORDINARY):
    threshold = fold_cosine(2*size,6,3)
    words = {w for w in WORDS if set(w).issubset(ordinary)}
    pivot_rule = partial(pivot,words=words)
    seams = {}
    results = {}
    stages = []
    for k in (4,5):
        folds = [fold_cosine(size,a,b) for a,b in ((3,k),(k,3))]
        signs = [REAL.cmp(x, threshold) for x in folds]
        seams[k] = dict(cap_pairs=[(3,k),(k,3)], strict_seam_signs=signs)
        if min(signs)<=0:
            continue
        for word in bracelets(size//2):
            start=first_layer(word,k)
            terminals,forward=traverse(start, False, IntervalSurface,pivot_rule=pivot_rule)
            check,backward=traverse(start, True, IntervalSurface,pivot_rule=pivot_rule)
            assert terminals.keys()==check.keys()
            physical=set()
            for _,facets in terminals.items():
                metric=certify_realization(facets)
                assert metric['status']=='realized'
                faces=[(f.ring,f.word) for f in facets]
                for i in allowed_marks(faces,k,size):
                    cap=faces[:i]+faces[i+1:]
                    rim=faces[i][0]
                    augmented=cut_antiprism(cap,rim)
                    key=code(augmented)
                    physical.add(key)
                    results.setdefault(key,dict(cap_pair=[3,k],first_layer=''.join(word),faces=augmented,
                        cap_vertices=metric['vertices'],cap_rim=rim,
                        geometry=verify_geometry(metric,cap,rim,augmented)))
            stages.append(dict(pair=[3,k],first_layer=''.join(word),forward=forward,
                               backward=backward,closed=sorted(physical)))
    assert seams[4]['strict_seam_signs']==[1,1] and seams[5]['strict_seam_signs']==[-1,1]
    assert len(stages)==len(bracelets(size//2))
    return dict(ordinary=ordinary,mixed=MIXED,seams=seams,stages=stages,closed_types=len(results),
                complete=True,models=results)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for certificate checks.')
    with ctx.workprec(192):
        record=census()
    save(OUT/'parquet-c16-direct-caps.json',record)
    print(record['seams'],record['closed_types'])
