"""Pentagon witnesses from all permitted openings in the archived Q27 frames.

A frame authorizes any subset of its standard sites. The old marked
triangle plays no role in the reduced-budget pass. Independent metric
certificates decide which subsets admit simultaneously positive lengths.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import chain
import argparse

from parquet_c5_witnesses import ALLOWED, BASE
from parquet_c6_full_hexagon_openings import circulation_separators, diagram_masks
from parquet_c20_collar import code
from parquet_sixty_43334_194_intrinsic import archive_records
from parquet_sixty_43334_194_prior import Diagram, subsets
from parquet_sixty_43334_folded_q27 import ARCHIVE, core_codes
from parquet_sixty_43443_remaining_families import symmetries
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_finite_union import move
from parquet_sixty_q27_two_core_audit import expand
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent_totals import OUT


def solve(task):
    key, darts, rec = task
    if any(a[0] not in (3,4,5,6) for a in darts):
        return key, None
    t = CoreTopology(darts)
    if not any(tuple(t.label[d] for d in face)==BASE for face in t.faces):
        return key, None
    sites = sorted(t.optional)
    assert sites == rec['site_vertex_darts']
    bits = {v: 1<<i for i,v in enumerate(sites)}
    dd = Diagram(len(bits))
    full = (1<<len(bits))-1
    region = 1
    for face in t.faces:
        slots = [bits.get(t.vid[d],0) if t.label[d]==3 else 0 for d in face]
        scope = sum(slots)
        permitted = []
        for mask in subsets(scope):
            w = tuple(x for bit,d in zip(slots,face,strict=True)
                      for x in ((6,6) if bit & mask else (t.label[d],)))
            if w in ALLOWED:
                permitted.append(dd.cube(mask,scope^mask))
        region = dd.apply(region,dd.any(permitted),True)
        if not region:
            return key,None
    group = symmetries(t,sites)
    frames = {move(allowed,g) for *_,allowed,_ in rec['occurrences'] for g in group}
    region = dd.apply(region,dd.any(dd.cube(0,full^allowed) for allowed in frames),True)
    if len(sites)==30:
        cuts = circulation_separators(t,sites)
        clauses = []
    else:
        cuts = rec.get('separator_pairs')
        if cuts is None:
            cuts = list(chain.from_iterable(b['separators'] for b in rec['relation_blocks']))
        clauses = rec['positive_clauses']
    masks = {m for m in diagram_masks(dd,region) if all(m&c for c in clauses)
             and all(bool(m&a)==bool(m&b) for a,b in cuts)}
    labelled = len(masks)
    reps = []
    while masks:
        m = next(iter(masks))
        images = {move(m,g) for g in group}
        assert images<=masks
        reps.append(min(images))
        masks.difference_update(images)
    return key,dict(labelled=labelled,masks=sorted(reps)) if reps else None


def expand_masks(task):
    key,darts,masks = task
    t = CoreTopology(darts)
    sites = sorted(t.optional)
    rows = {}
    for mask in masks:
        faces = expand(t,{v for j,v in enumerate(sites) if mask & (1<<j)})
        assert any(w==BASE for r,w in faces) and all(w in ALLOWED for r,w in faces)
        name = code(faces)
        assert name not in rows
        rows[name] = dict(faces=faces,core=key,mask=mask)
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['count','maps'])
    p.add_argument('--workers',type=int,default=3)
    a=p.parse_args()
    codes=core_codes(load(ARCHIVE/'classification.json'))
    path=OUT/'parquet-c5-core-openings.json.gz'
    with ProcessPoolExecutor(a.workers) as pool:
        if a.stage=='count':
            records=archive_records()
            assert set(records)==set(codes)
            rows={k:r for k,r in pool.map(solve,((k,d,records[k][0]) for k,d in codes.items()),chunksize=4) if r}
            save(path,rows)
            print(len(rows),sum(len(v['masks']) for v in rows.values()),flush=True)
        else:
            rows=load(path)
            jobs=((k,codes[k],v['masks'][i:i+20]) for k,v in rows.items() for i in range(0,len(v['masks']),20))
            models={}
            for part in pool.map(expand_masks,jobs,chunksize=1):
                assert models.keys().isdisjoint(part)
                models.update(part)
            save(OUT/'parquet-c5-core-models.json.gz',models)
            print(len(models))
