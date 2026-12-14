"""Grow the fold section x=-sqrt(5)/3 across all its surviving 4444 layers.

Use this section as a source of certified closed maps. In the continuous
rows a completed section alone cannot certify the entire fold interval.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import cache

from flint import ctx
from parquet_c5_quad import WORDS, LABELS, ADJACENT
from parquet_c6_quad_rims import gap_possible
from parquet_hp_outer import ball
from parquet_layer_links import fold_id, fold_cosine
from parquet_mixed_chains import REAL
from parquet_rim10_search_topology import encode, Invalid
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_q27_exact_read import read_exact
from parquet_smallz_four_anchors import search
from parquet_smallz_four_growth import consistent, menu
from parquet_z_3344_paired_anchors import load, save
from parquet_z_4444_continuous_cover import obligations, rim_pass
from parquet_z_4444_global_rim_fixed import frames, point
from parquet_z_4444_neighbor_support_cover import Cover
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT

GOLD = 'Div(Neg(Sqrt(5)), 3)'
FOLDER = OUT.parent/'tmp'/'parquet-smallz-four-golden'

@cache
def inside_fold_interval(b):
    cover = Cover(1024).covers[b]
    value = read_exact(GOLD)
    return REAL.lt(cover.lo,value) and REAL.lt(value,cover.hi)


def check(job):
    ring, row = job
    b, i = row['belt'], row['orbit']
    with ctx.workprec(192):
        if not inside_fold_interval(b):
            verdict='outside strict fold interval'
            save(FOLDER/f'{b}.{i}.json.gz',dict(belt=b,layers=[dict(orbit=i,points=[dict(fold=GOLD,verdict=verdict)])]))
            return b,i,verdict,None
        es, spokes = point(ring, GOLD)
        hs = tuple(map(ball, map(fold_cosine, spokes)))
        rim = tuple((tuple(labels), tuple(ids)) for labels, ids in row['rim'])
        tests = obligations(hs, words=WORDS, allowed=LABELS, adjacent=ADJACENT, gap_possible=gap_possible)
        result = dict(verdict='point excluded by exterior collar')
        if rim_pass(rim, tests, True) and consistent(rim, lambda v:menu(v, hs)) != 'inconsistent':
            frame = frames(ring, es)
            if frame is None:
                result = dict(verdict='coincident planes')
            else:
                p,c = (tuple(map(tuple,row[k])) for k in ('edge_words','corner_words'))
                try:
                    fs = encode(first_disk(dict(edge_words=p,corner_words=c),frame,FACE))
                    result = dict(verdict='fixed fold walked', **search(fs,ring))
                except Invalid:
                    result = dict(verdict='invalid initial disk')
        save(FOLDER/f'{b}.{i}.json.gz',dict(belt=b,layers=[dict(orbit=i,points=[dict(fold=GOLD,**result)])]))
        return b,i,result['verdict'],result.get('stats')


def jobs():
    done = set()
    for f in (OUT.parent/'tmp'/'parquet-smallz-four-anchors').glob('*.json.gz'):
        record = load(f)
        for layer in record['layers']:
            if any(p['fold']==GOLD for p in layer['points']):
                done.add((record['belt'],layer['orbit']))
    with ctx.workprec(192):
        cv = Cover(1024)
        x = fold_id(read_exact(GOLD))
        src = load(OUT/'parquet-smallz-4444-polar.json.gz')['belts']
        rings = {s['belt']:tuple(map(tuple,s['sectors']))
                 for s in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']}
        for group in src:
            b = group['belt']
            for r in group['layers']:
                i = r['orbit']
                if (b,i) in done or (FOLDER/f'{b}.{i}.json.gz').exists():
                    continue
                if cv.point(b,x) & sum(1<<j for j in r['bins']):
                    yield rings[b],r


if __name__=='__main__':
    FOLDER.mkdir(exist_ok=True,parents=True)
    work=list(jobs())
    print('remaining golden sections', len(work),flush=True)
    with ProcessPoolExecutor(3) as pool:
        for result in as_completed([pool.submit(check,j) for j in work]):
            print(*result.result(),flush=True)
