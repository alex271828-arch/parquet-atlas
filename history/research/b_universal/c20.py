"""Exhaust the C20, C16 and C12 caps in pass B, including B during growth.

Run python3.10 research/b_universal/c20.py from the project root.
The input is the collar reduction in c20.tex. No cap, core or PP list is read.
Full dart tuples identify maps. Digests are only labels in the report.
"""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import sys

from flint import ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'research'))
from parquet_c20_collar import cut_antiprism, verify_geometry
from parquet_gj_angle_checks import fold_cosine
from parquet_layer_links import fold_id
from parquet_mixed_chains import REAL
from parquet_rim8_frames import edge_directions
from parquet_rim10_realization import certify_realization
from parquet_rim10_search_topology import Invalid, Surface, encode, map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_single_quad_lazy import candidate, endpoint
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint

T, A, Z, B = (3,)*3, (3,6,3,6), (3,3,6,6), (3,6,6,6,6)


def rotations(w):
    return {w[i:]+w[:i] for i in range(len(w))}


def menu(n):
    constant = {(k,)*k for k in (3,4,5,6,8,10,12,16,20) if k <= n}
    return sorted(constant | rotations(A) | rotations(Z) | rotations(B))


def bracelets(size):
    return sorted({min(rotations(x) | rotations(x[::-1]))
                   for x in product((T,Z), repeat=size)})


def start(k, bracelet):
    """Attach the alternating panels to the temporary section face."""
    m = 2*len(bracelet)
    base = (m,)*m
    zero, one = REAL(0), REAL(1)
    normal, first = (zero,zero,-one), (one,zero,zero)
    dirs = edge_directions((normal,first), base)
    facets = encode([(tuple(range(m)),base,normal,dirs)])
    panels = [w for x in bracelet for w in (x,(k,)*k)]
    for i, w in enumerate(panels):
        skin, e = Surface(facets), (i,(i+1)%m)
        d = fold_id(fold_cosine(m,w[0],k if i%2 == 0 else 3))
        addition = candidate(skin,e,d,w)
        assert addition is not None
        facets = skin.advance(e,addition)
    return facets


def options(skin, e, words):
    a, b = endpoint(skin.starts[e], True), endpoint(skin.ends[e], False)
    if a is None and b is None:
        return None
    # The new panel traverses e backwards. An unbounded endpoint contributes
    # no constraint. The other supplies a finite set of possible folds.
    folds = {h for _, h in (a if a is not None else b)}
    return [x for h in sorted(folds) for w in words
            if (a is None or (w[1],h) in a) and (b is None or (w[0],h) in b)
            and (x := candidate(skin,e,h,w)) is not None]


def grow(initial, words, reverse):
    stack, closed, counts = [initial], {}, Counter()
    while stack:
        facets = stack.pop()
        counts['nodes'] += 1
        try:
            skin = Surface(facets)
        except Invalid:
            counts['invalid'] += 1
            continue
        if not skin.starts:
            assert len(skin.rays) - len(skin.halfedges)//2 + len(facets) == 2
            faces = [(f.ring,f.word) for f in facets]
            # An auxiliary colour distinguishes the section before we delete it.
            marked = [(faces[0][0], (110,)*len(faces[0][0])), *faces[1:]]
            closed.setdefault(map_code(marked,None), facets)
            counts['closed'] += 1
            continue
        best = None
        for edge in (reversed(skin.starts) if reverse else skin.starts):
            choices = options(skin,edge,words)
            if choices is not None and (best is None or len(choices) < len(best[1])):
                best = edge, choices
                if not choices:
                    break
        if best is None:
            raise RuntimeError('No finite edge. This is an unresolved branch.')
        edge, choices = best
        if not choices:
            counts['empty'] += 1
        stack.extend(skin.advance(edge,x) for x in choices)
    return closed, counts


def run():
    rows, types, cores, witnesses = [], set(), defaultdict(list), []
    for n, k in ((12,4),(16,4),(20,4),(20,5)):
        for bracelet in bracelets(n//4):
            seed = start(k,bracelet)
            closed, forward = grow(seed,menu(n),False)
            check, backward = grow(seed,menu(n),True)
            assert closed.keys() == check.keys()
            row = dict(base=n, k=k, panels=''.join('T' if x == T else 'Z' for x in bracelet),
                       forward=forward, backward=backward, caps=len(closed), with_B=0)
            rows.append(row)
            for rooted, facets in sorted(closed.items()):
                if not any(f.word in rotations(B) for f in facets):
                    continue
                row['with_B'] += 1
                metric = certify_realization(facets)
                assert metric['status'] == 'realized'
                rim = facets[0].ring
                cap = [(f.ring,f.word) for f in facets[1:]]
                full = cut_antiprism(cap,rim)
                geometry = verify_geometry(metric,cap,rim,full)
                code = map_code(full,None)
                if code in types:
                    continue
                types.add(code)
                core, removed = contract(code)
                cores[core].append(fingerprint(code))
                witnesses.append(dict(type=fingerprint(code), marked_cap=fingerprint(rooted),
                                      core=fingerprint(core), contracted_edges=removed,
                                      rim=rim, cap=cap, vertices=metric['vertices'], collar=geometry))
    assert len({w['type'] for w in witnesses}) == len(types)
    assert len({fingerprint(c) for c in cores}) == len(cores)
    totals = dict(starts=len(rows), forward=sum(r['forward']['nodes'] for r in rows),
                  backward=sum(r['backward']['nodes'] for r in rows),
                  caps=sum(r['caps'] for r in rows), marked_B=sum(r['with_B'] for r in rows),
                  unmarked_B=len(types), ordinary_cores=len(cores))
    return dict(totals=totals, rows=rows, cores=[
        dict(id=fingerprint(c), darts=c, types=sorted(ids), count=len(ids))
        for c,ids in sorted(cores.items())], witnesses=witnesses)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled.')
    with ctx.workprec(192):
        result = run()
    atomic_json(ROOT / 'output/b-universal/c20.json',result)
    print(result['totals'])
    for row in result['cores']:
        print(row['id'], row['count'])
