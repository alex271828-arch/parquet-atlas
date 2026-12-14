"""Enumerate belt 81 by contracting all ordinary (5,6,6) edges.

This uses the full Q27 *angular* census before its requirement that two of
the three marked sites open. Here all three must open, and every expanded
face is tested against the six-word pass-six budget.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
import argparse
import json

import networkx as nx
from parquet_c20_collar import code as map_key
from parquet_c6_anchored import LABELS, OUT, WORDS
from parquet_sixty_43334_folded_q27 import ARCHIVE, core_codes
from parquet_sixty_43334_194_intrinsic import archive_records
from parquet_sixty_43334_194_prior import Diagram, subsets
from parquet_sixty_43443_remaining_families import symmetries
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_finite_union import move
from parquet_sixty_q27_two_core_audit import expand
from parquet_z_3344_paired_anchors import save, load


def diagram_masks(dd, p, i=0, mask=0):
    if p == 0:
        return
    if i == dd.n:
        assert p == 1
        yield mask
        return
    level, low, high = dd.nodes[p]
    if level != i:
        low = high = p
    yield from diagram_masks(dd, low, i+1, mask)
    yield from diagram_masks(dd, high, i+1, mask | 1 << i)


def circulation_separators(t, sites):
    # The twelve pentagons recover the original icosahedron; its edges are
    # in bijection with the thirty optional sites of this canonical map.
    ref = load(ARCHIVE.parent / 'q27-icosahedral-circulations.json')
    graph = nx.Graph(list(tuple(v[1] for v in t.optional[s]) for s in sites))
    standard = nx.Graph(ref['edges'])
    correspondence = next(nx.isomorphism.GraphMatcher(graph,standard).isomorphisms_iter())
    ledger = {tuple(sorted(e)):a for e,a in zip(ref['edges'],ref['edge_to_K6_arc'],strict=True)}
    arcs = [ledger[tuple(sorted(correspondence[x[1]] for x in t.optional[s]))] for s in sites]
    cuts = []
    for subset in range(1,32):
        leaving = sum(1<<j for j,(a,b) in enumerate(arcs) if subset>>a&1 and not subset>>b&1)
        entering = sum(1<<j for j,(a,b) in enumerate(arcs) if subset>>b&1 and not subset>>a&1)
        assert entering and leaving
        cuts.append((entering, leaving))
    return cuts


def solve(task):
    key,darts,rec = task
    if any(row[0] not in LABELS for row in darts):
        return key, None
    t = CoreTopology(darts)
    sites = sorted(t.optional)
    assert rec['site_vertex_darts'] == sites
    bits = {v:1<<i for i,v in enumerate(sites)}
    full = (1<<len(sites))-1
    dd = Diagram(len(sites))
    meet = lambda a,b: dd.apply(a,b,True)
    region = 1
    for face in t.faces:
        slots = [bits.get(t.vid[d],0) if t.label[d] == 3 else 0 for d in face]
        scope = sum(slots)
        allowed = []
        for mask in subsets(scope):
            word = tuple(x for bit,d in zip(slots,face,strict=True)
                         for x in ((6,6) if bit & mask else (t.label[d],)))
            if word in WORDS:
                allowed.append(dd.cube(mask,scope^mask))
        region = meet(region,dd.any(allowed))
        if region == 0:
            return key,None
    group = symmetries(t,sites)
    # Use the actual marked triangle and standard-site set from each
    # exact frame. This also covers the six XFF angular occurrences.
    modes = {(move(allowed,g),move(mark,g))
             for *_,allowed,mark in rec['occurrences'] for g in group}
    region = meet(region,dd.any(dd.cube(mark,full^allowed) for allowed,mark in modes))
    if not region:
        return key,None
    if len(sites) == 30:
        cuts = circulation_separators(t, sites)
        clauses = []
    else:
        cuts = rec.get('separator_pairs')
        if cuts is None:
            cuts = list(chain.from_iterable(block['separators'] for block in rec['relation_blocks']))
        clauses = rec['positive_clauses']
    masks = set(m for m in diagram_masks(dd,region) if all(m&c for c in clauses) and
                all(bool(m&a)==bool(m&b) for a,b in cuts))
    total = len(masks)
    if total == 0:
        return key,None
    if len(sites) == 30:
        ref = load(ARCHIVE.parent / 'q27-icosahedral-circulations-audit.json')
        marks = {m for _,m in modes}
        hist = Counter(sum(m&mark == mark for mark in marks) for m in masks)
        assert hist == {k:v for k,v in ref['no_B_by_fully_open_triangles'] if k}
    reps = []
    while masks:
        first = next(iter(masks))
        orbit = {move(first,g) for g in group}
        assert orbit <= masks
        masks.difference_update(orbit)
        reps.append(min(orbit))
    return key,dict(labelled=total, representatives=sorted(reps))


def maps(task):
    key, darts, masks = task
    t = CoreTopology(darts)
    sites = sorted(t.optional)
    out = {}
    for mask in masks:
        faces = expand(t,{v for j,v in enumerate(sites) if mask & (1<<j)})
        assert all(w in WORDS for r,w in faces)
        name = map_key(faces)
        assert name not in out
        edges = {(v,r[(i+1)%len(r)]):j for j,(r,w) in enumerate(faces) for i,v in enumerate(r)}
        stars = {v:[] for r,_ in faces for v in r}
        for r,w in faces:
            for v,a in zip(r,w,strict=True):
                stars[v].append(a)
        layers = []
        for r,w in faces:
            if w != (6,)*6 or any(sorted(stars[v]) != [5,6,6] for v in r):
                continue
            neighboring = [faces[edges[r[(i+1)%6],v]][1] for i,v in enumerate(r)]
            assert sum(ww == (5,)*5 for ww in neighboring) == 3
            assert all(ww == (5,)*5 or ww == (6,)*6 or sorted(ww)==[3,3,6,6] for ww in neighboring)
            layers.append(1+sum(ww == (6,)*6 for ww in neighboring))
        assert layers
        out[name] = dict(core=key,mask=mask,faces=faces,layers=sorted(layers))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=('count','maps'))
    p.add_argument('--workers',type=int,default=4)
    a = p.parse_args()
    master = load(ARCHIVE/'classification.json')
    codes = core_codes(master)
    proof = OUT/'parquet-c6-belt81-families.json.gz'
    if a.stage == 'count':
        records = archive_records()
        assert set(records)==set(codes)
        tasks = [(k,c,records[k][0]) for k,c in codes.items()]
        with ProcessPoolExecutor(a.workers) as pool:
            families = {k:r for k,r in pool.map(solve,tasks,chunksize=4) if r}
        total = sum(len(x['representatives']) for x in families.values())
        save(proof, dict(angular_cores=len(codes),types=total,families=families))
        print(len(families),total,flush=True)
    else:
        census = load(proof)
        jobs = [(k,codes[k],r['representatives'][j:j+12]) for k,r in census['families'].items()
                for j in range(0,len(r['representatives']),12)]
        models = {}
        with ProcessPoolExecutor(a.workers) as pool:
            for part in pool.map(maps,jobs):
                assert not set(part).intersection(models)
                models.update(part)
        assert len(models)==census['types']
        save(OUT/'parquet-c6-belt81-models.json.gz',models)
        print(len(models),flush=True)


if __name__=='__main__':
    main()
