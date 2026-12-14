"""Exhaust pass B on the alphabet T R P H C8 A Z B, with C8 present.

Run python3.10 -B research/b_universal/eight/eight.py from the project root.
No core list, PP list or saved search is read. Use a fresh interpreter.
"""
import sys
from collections import Counter
from functools import cache
from pathlib import Path

from flint import ctx

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT/'research'/'b_universal'), str(ROOT/'research')]
from c20 import menu
from census import dump_maps
from from_z import base
import parquet_c8_anchored as anchor
import parquet_c8_quad as quad
from parquet_c10_witnesses import physical_fans
from parquet_face_domains import get_catalogue
from parquet_gj_angle_checks import fold_cosine as cosine
from parquet_hp_outer import ball
from parquet_layer_links import fold_cosine
from parquet_mixed_chains import REAL
from parquet_pass_b_empty_octagons import generate
from parquet_rim10_search_topology import Invalid, encode, map_code
from parquet_sixty_pentagon_trivalent import RETIRED
from parquet_sixty_single_quad_lazy import CATALOGUE
from parquet_z_4444_continuous_cover import obligations, rim_pass

OCT = (8,)*8
LABELS = frozenset((3,4,5,6,8))
WORDS = frozenset(menu(8))
PAIRS = sorted({w[:2] for w in WORDS})
OUT = ROOT/'output/b-universal/eight'
# Reuse the pass-8 geometry. All forms of B are admitted from the outset.
anchor.BUDGET = get_catalogue(RETIRED | {(n,)*n for n in (10,12,16,20)})
anchor.BELTS = OUT/'belts.json'
assert WORDS == {w for j in LABELS for w in anchor.BUDGET.corner_words(j)}
assert WORDS <= {w for j in LABELS for w in CATALOGUE.corner_words(j)}
quad.WORDS = WORDS
quad.CAT = anchor.BUDGET


def tests(hinges):
    return obligations(hinges, words=sorted(WORDS), allowed=LABELS, adjacent=PAIRS)


def rim(panels, corners):
    """Ordered exposed chains, with the spoke fold preceding each fan sector.

    A triangle over a base edge identifies its two upper vertices. A triangle
    touching only a base corner has an edge joining the two upper vertices.
    """
    slots = []
    for i, (panel, corner) in enumerate(zip(panels, corners, strict=True)):
        if corner:
            slots.append((corner[1:], 2*i))
        slots.append((panel[:1:-1], 2*i+1))
    vertices = []
    for i, (path, _) in enumerate(slots):
        if len(path) == 1:
            continue
        vertices.extend(((z,), ()) for z in path[1:-1])
        labels, ids = [path[-1]], []
        j = i
        while True:
            j = (j+1) % len(slots)
            following, hinge = slots[j]
            labels.append(following[0])
            ids.append(hinge)
            if len(following) > 1:
                break
        vertices.append((tuple(labels), tuple(ids)))
    assert vertices
    return vertices


def extend(ring, ids, layers):
    """Unbounded walk of all surviving disks. A free edge set is reported."""
    counts = Counter()
    answers, unresolved = {}, []
    frames = anchor._frames(ring, ids, OCT)
    for e, b in layers:
        layer = dict(edge_words=e, corner_words=b)
        try:
            start = encode(anchor.first_disk(layer, frames, OCT))
        except (anchor.IncompatiblePanels, Invalid):
            counts['invalid_layer'] += 1
            continue
        stack = [start]
        while stack:
            fs = stack.pop()
            counts['nodes'] += 1
            try:
                skin = anchor.IntervalSurface(fs)
            except Invalid:
                counts['invalid'] += 1
                continue
            if not skin.starts:
                assert len(skin.rays)-len(skin.halfedges)//2+len(fs) == 2
                faces = [(f.ring, f.word) for f in fs]
                answers[map_code(faces, None)] = faces
                counts['closed'] += 1
                continue
            pivot = anchor.pivot(skin, False, words=WORDS)
            if pivot is None:
                counts['free'] += 1
                assert fs == start
                unresolved.append((e, b))
                continue
            edge, options = pivot
            if not options:
                counts['empty'] += 1
            stack.extend(skin.advance(edge, option) for option in options)
    return counts, answers, unresolved


def anchored():
    rows, models, free = [], {}, []
    rings = anchor.angular()['belts']
    assert len(rings) == 44 and len(quad.belt_rings()) == 9
    for i, r in enumerate(rings, 1):
        layers = anchor.firstlayers((i,r))['layers']
        if not layers:
            rows.append(dict(belt=i, layers=0, rim=0))
            continue
        sf = anchor.layer_spokes(OCT,r)
        check = tests(tuple(ball(x) for pair in sf for x in pair))
        kept = [v for v in layers if rim_pass(rim(*v), check, True)]
        st, answers, open_cases = (extend(r, anchor.hinges(r), kept)
                                   if kept else (Counter(), {}, []))
        models.update(answers)
        free.extend(open_cases)
        rows.append(dict(belt=i, layers=len(layers), rim=len(kept), stats=st,
                         distinct=len(answers)))
    # The only undetermined disk is exactly the eight-wall cupola.
    ((edges, corners),) = free
    assert corners == ((),)*8
    assert edges in (((4,)*4,(6,6,3,3))*4, ((6,6,3,3),(4,)*4)*4)
    return rows, models


@cache
def phases(r):
    # An all-quadrivalent parent in B would contradict the independent
    # quadrivalent calculation. The actual parent maps also pass this check.
    assert any(len(f)==2 for f in r)
    folds = anchor.hinges(r)
    assert folds is not None
    walls = cosine(8,3,4), cosine(8,4,3)
    return tuple(p for p in (0,1)
                 if all(REAL.gt(fold_cosine(x)+walls[(j-p)%2],0)
                        for j,x in enumerate(folds)))


def caps(data):
    count = 0
    parents, children = set(), set()
    for k,fs in data.items():
        fresh = 1+max(v for f,_ in fs for v in f)
        top = tuple(range(fresh,fresh+8))
        for seat,r in physical_fans(fs,OCT):
            for p in phases(r):
                ring = fs[seat][0]
                child = fs[:seat]+fs[seat+1:]+[(top,OCT)]
                for i,v in enumerate(ring):
                    j = (i+1)%8
                    word = (3,3,6,6) if i%2==p else (4,)*4
                    child.append(((v,ring[j],top[j],top[i]),word))
                count += 1
                parents.add(k)
                co = map_code(child,None)
                assert co in data
                children.add(co)
    return dict(parents=len(parents), marked=count, children=len(children))


def main():
    # Import after setting the enlarged alphabet in the geometric routines.
    from continuous import check_all
    OUT.mkdir(exist_ok=True,parents=True)
    rows, models = anchored()
    data = {k:v for k,v in models.items()
            if any(sorted(w)==[3,6,6,6,6] for _,w in v)}
    summary = dict(anchored=len(rows), layers=sum(row['layers'] for row in rows),
                   rim=sum(row['rim'] for row in rows), closed_maps=len(models),
                   with_B=len(data))
    print(summary,flush=True)
    anchor.save(OUT/'anchored.json',rows)
    summary['quadrivalent'] = check_all(quad, WORDS, tests, rim, extend)
    summary['cupola'] = caps(data)
    bank, cubes, cupolas = generate()
    assert bank == set(data)
    assert all(all(a!=5 for a,_,_ in k) for k in bank)
    bases = Counter(map(base,bank))
    summary.update(cube=sum(cubes.values()), cupolas=sum(cupolas.values()),
                   bases=len(bases), cores=len(bank), multiplicities=sorted(bases.values()))
    dump_maps(OUT/'bases.json.gz',bases)
    dump_maps(OUT/'cores.json.gz',bank)
    anchor.save(OUT/'result.json',summary)
    print(summary,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with ctx.workprec(224):
        main()
