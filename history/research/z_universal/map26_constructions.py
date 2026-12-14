"""Recognize the two pentagonal caps in the enumerated 26-vertex maps."""
from argparse import ArgumentParser
from collections import Counter
from itertools import pairwise
import json
from pathlib import Path
import networkx as nx

def edges(vertices):
    return {tuple(sorted(pair)) for pair in pairwise(vertices + vertices[:1])}

def boundary(faces):
    counts = Counter(e for f in faces for e in edges(f['vertices']))
    return {e for e, n in counts.items() if n == 1}

def recognize(record):
    faces = record['faces']
    triangles = [f for f in faces if f['type']=='T']
    pentagons = [f for f in faces if f['type']=='P']
    trapezoids = [f for f in faces if f['type']=='Z']
    assert len(triangles)==len(trapezoids)==5 and len(pentagons)==11
    assert len(set.intersection(*(set(f['vertices']) for f in triangles)))==1
    inner = {tuple(sorted(v for v,a in zip(f['vertices'],f['angles']) if a==120)) for f in trapezoids}
    outer = {tuple(sorted(v for v,a in zip(f['vertices'],f['angles']) if a==60)) for f in trapezoids}
    lids = [f for f in pentagons if edges(f['vertices'])==inner]
    assert len(lids)==1 and boundary(trapezoids+[lids[0]])==outer
    restored = [edges(f['vertices']) for f in pentagons if f!=lids[0]]
    restored.extend([boundary(triangles),outer])
    assert len(restored)==12 and all(len(r)==5 for r in restored)
    graph=nx.Graph(set.union(*restored))
    assert nx.is_isomorphic(graph,nx.dodecahedral_graph())
    dual=nx.Graph()
    for i, first in enumerate(restored):
        for j in range(i):
            if first & restored[j]: dual.add_edge(i,j)
    assert nx.is_isomorphic(dual,nx.icosahedral_graph())
    return dict(id=record['id'],recovered_parent='dodecahedron',cap_face_distance=nx.shortest_path_length(dual,10,11))

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('maps',type=Path);p.add_argument('output',type=Path)
    args=p.parse_args()
    result=sorted((recognize(s) for s in json.loads(args.maps.read_text())['surfaces']),key=lambda r:r['cap_face_distance'])
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    for r in result:print(r['id'][:12],r['cap_face_distance'])
