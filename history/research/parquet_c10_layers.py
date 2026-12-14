"""Exposed vertex tests for pass 10 rings fixed by a trivalent anchor.

Choose full panel words in cyclic order. Finish each exposed link as soon as
its two delimiting panels are known; this prunes entire assignment subtrees.
"""
from functools import cache
from math import prod

from flint import ctx
from parquet_c10_belts import LABELS,N
from parquet_belt_symmetry import belt_symmetries
from parquet_face_domains import get_catalogue
from parquet_layer_belts import layer_spokes, layer_word_domains
from parquet_layer_links import fold_id, fold_cosine, outer_link
from parquet_octagon_layers import linked_assignments, orbit
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent import RETIRED
from parquet_z_trivalent_layers import restricted_gap
from parquet_z_trivalent_totals import OUT,read

SEED=(N,)*N
BUDGET=get_catalogue(RETIRED|{(k,)*k for k in (12,16,20)})
ALLOWED=frozenset(LABELS)

@cache
def allowed(labels,folds):
    return outer_link(labels,tuple(map(fold_cosine,folds))) and restricted_gap(labels,folds,ALLOWED)


def layers(row):
    ring=tuple(map(tuple,row['sectors']))
    panels,wedges=layer_word_domains(ring,BUDGET)
    assert any(len(f)==2 for f in ring)
    assert all(set(w)<=ALLOWED for domains in (panels,wedges) for ws in domains for w in ws)
    spokes=layer_spokes(SEED,ring)
    group=belt_symmetries(SEED,ring)
    def check_link(labels,cosines):
        return allowed(labels,tuple(map(fold_id,cosines)))
    results={min(orbit(item,group))
             for item in linked_assignments(ring,panels,wedges,spokes,check_link)}
    return dict(id=row['id'],indexed_assignments=prod(len(ws) for ws in (*panels,*wedges)),
                survivors=len(results),layers=sorted(results))


if __name__=='__main__':
    data=read('parquet-c10-belts.json')
    with ctx.workprec(192):
        rows=[layers(row) for row in data['belts'] if any(len(f)==2 for f in row['sectors'])]
    save(OUT/'parquet-c10-anchored-layers.json',rows)
    print([(r['id'],r['survivors']) for r in rows],flush=True)
