"""Build and verify the Triangles and their extensions index and 3D packs.

Run from CRP in this order:

    python3.10 research/parquet_triangles_explorer_index.py --forms-only
    python3.10 research/parquet_triangles_layout.py
    python3.10 research/parquet_triangles_realizations.py
    python3.10 research/parquet_triangles_explorer_index.py --check

The register determines the permitted tip placements up to symmetry. For
each resulting core the intrinsic opening rules and the full map stabilizer
determine its opening patterns. Every representative is checked against its
independently assembled angle-labelled map with --check.
"""
import argparse
import json
from collections import Counter, defaultdict
from itertools import permutations as orderings
from pathlib import Path

from parquet_diamond_explorer_index import reconstruct
from parquet_pass_b_saturated_parents import CoreTopology
from parquet_paths_explorer_index import build as build_family, complete
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_triangles_realizations import load_cores
from parquet_wheel_explorer_index import contacts, permutations

EDGES = {14:'AB BC AC AD', 15:'AB BC AC AD BE', 16:'AB BC AC AD DE', 17:'AB BC AC'}
EXPECTED = {14:(5,22,112), 15:(1,10,46), 16:(1,3,44), 17:(3,3,16)}


def index_form(form, records, number):
    t = CoreTopology(form)
    shape, = {int(r['row']['shape']) for r in records}
    template_id, = {r['row']['template'] for r in records}
    group = list(permutations(t))
    labels = ''.join(sorted(set(EDGES[shape])-{' '}))
    edges = [(labels.index(a),labels.index(b)) for a,b in EDGES[shape].split()]
    # Of all graph isomorphisms take the first in canonical face order.
    # Equivalence under the full map group is handled independently.
    pairs = set(contacts(t))
    involved = sorted({i for pair in pairs for i in pair})
    assert len(involved)==len(labels)
    nodes = next(list(p) for p in orderings(involved)
                 if {tuple(sorted((p[a],p[b]))) for a,b in edges}==pairs)
    tip_faces = {g[v] for r in records for v in r['caps'] for g in group}
    assert tip_faces<=set(nodes)<=t.pentagons
    vi = {s[0]:i for i,s in enumerate(t.stars)}
    faces = [[[vi[t.vid[d]] for d in f],[t.label[d] for d in f]] for f in t.faces]
    site = {tuple(sorted((nodes.index(i), nodes.index(j)))):vi[v]
            for (i,j),v in zip(contacts(t),t.optional)}
    points = [site[e] for e in edges]
    # The first three sites are exactly the vertices of one equilateral
    # face of the completed surface, fixed by the entire symmetry group.
    center, = [i for i,(v,w) in enumerate(faces) if set(v)==set(points[:3])]
    assert faces[center][1]==[3,3,3] and all(g[center]==center for g in group)
    assert len(edges)==len(t.optional)
    assert ' '.join(labels[i]+labels[j] for i,j in edges)==EDGES[shape]
    assert group[0]==list(range(len(faces)))
    eligible = ''.join(a for a,v in zip(labels,nodes) if v in tip_faces)
    return dict(id=fingerprint(form), shape=shape, template=number, template_id=template_id,
                nodes=nodes, labels=labels, edges=edges, points=points, faces=faces, center=center,
                group=group, eligible=eligible, cores=[])


def forms():
    records = defaultdict(list)
    for row,code in load_cores():
        form,core = complete(code,row)
        records[form].append(core)
    assert len(records)==10
    # In this family the direct completion and the register template coincide.
    ordered = sorted(records, key=lambda f:(int(records[f][0]['row']['shape']),fingerprint(f)))
    result = []
    for number,form in enumerate(ordered,1):
        f = index_form(form,records[form],number)
        assert f['template_id']==f['id']
        result.append((f,records[form]))
    return result


def build(args):
    build_family(args, family='triangles', expected=EXPECTED, form_source=forms)
    if args.check:
        check_centers(args.dest)


def check_centers(dest):
    """Opening a corner of the triangle adds one side. One or two tips
    among A,B,C also add one side in total, after the tip edges collapse.
    """
    text = (dest/'triangles-data.js').read_text()
    index = json.loads(text.removeprefix('const TrianglesData = ').strip().removesuffix(';'))
    sizes = Counter()
    for j,f in enumerate(index,1):
        models = json.loads((dest/'triangles'/f'{j}.json').read_text())
        for c,g in zip(f['cores'],models,strict=True):
            assert (c['tips']&7).bit_count()<=2
            for m in c['masks']:
                n = 3+bool(c['tips']&7)+(m&7).bit_count()
                for perm in f['group']:
                    assert perm[f['center']]==f['center']
                    center = sorted(perm[k] for k,v,w in g['faces']).index(f['center'])
                    v,w = reconstruct(g,perm,m)[center]
                    assert len(v)==n and w.count(3)==6-n and w.count(6)==2*(n-3)
                sizes[n] += 1
    assert sizes=={3:23,4:86,5:82,6:27}


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dest',type=Path,default=Path('tmp/triangles-dist'))
    cli.add_argument('--forms',type=Path,default=Path('tmp/triangles-forms.json'))
    cli.add_argument('--layout',type=Path,default=Path('tmp/triangles-layout.json'))
    cli.add_argument('--source',type=Path,default=Path('tmp/triangles-real.json'))
    cli.add_argument('--forms-only',action='store_true')
    cli.add_argument('--index-only',action='store_true')
    cli.add_argument('--check',action='store_true')
    build(cli.parse_args())
