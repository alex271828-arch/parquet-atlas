"""Check the full first layers of every unwitnessed anchored angular belt."""
from collections import Counter
from flint import ctx
from parquet_c10_belts import N, window, advance
from parquet_c10_layers import SEED
from parquet_layer_links import fold_id
from parquet_rim10_search_topology import Invalid, encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_completion import _frames, IncompatiblePanels
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT, read


def frames(ring):
    j=next(k for k,p in enumerate(ring) if len(p)==2)
    initial=window(ring[j])[0]
    x=initial
    hinges=[None]*N
    for k in range(N):
        i=(j+k)%N
        x=advance(ring[i],x)
        assert x is not None
        hinges[i]=fold_id(x)
    assert x==initial
    return _frames(ring,tuple(hinges),SEED)


def exclude(row, layers):
    ring = tuple(map(tuple, row['sectors']))
    if not layers:
        return dict(reason='no first layer passes the exposed vertex links', layers=0)
    try:
        fr = frames(ring)
    except IncompatiblePanels as exc:
        return dict(reason=str(exc), layers=len(layers))
    reasons = Counter()
    for panels,wedges in layers:
        assignment = dict(edge_words=tuple(map(tuple,panels)), corner_words=tuple(map(tuple,wedges)))
        try:
            surface = IntervalSurface(encode(first_disk(assignment,fr,SEED)))
        except (Invalid,IncompatiblePanels) as exc:
            reasons[str(exc)] += 1
        else:
            raise ArithmeticError(f"Undecided rim on belt {row['id']}: {len(surface.starts)} exposed edges")
    return dict(reason='incompatible exposed rim', layers=len(layers), obstructions=dict(reasons))


def census():
    rows = read('parquet-c10-belts.json')['belts']
    witnessed = set(map(int,read('parquet-c10-witnesses.json')['witnesses']))
    first = {r['id']:r['layers'] for r in read('parquet-c10-anchored-layers.json')}
    return {row['id']:exclude(row,first[row['id']]) for row in rows
            if row['id'] in first and row['id'] not in witnessed}


if __name__=='__main__':
    with ctx.workprec(192):
        excluded=census()
    save(OUT/'parquet-c10-fixed-exclusions.json',excluded)
    print(len(excluded),'anchored belts excluded;',sum(r['layers'] for r in excluded.values()),'first layers')
