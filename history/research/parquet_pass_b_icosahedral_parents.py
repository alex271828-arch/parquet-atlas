"""Generate the vertex-truncation families on the icosahedron without a core whitelist."""
from collections import Counter
import json

from igraph import Graph

from parquet_pass_b_vertex_parents import OUT, CoreTopology, atomic_json, clip, fingerprint


def run():
    families = json.loads((OUT/'vertex-parent-families.json').read_bytes())
    ico, = (r for r in families['roots']
            if len(r['darts']) == 60 and all(x[0]==3 for x in r['darts'])
            and all(len(s)==5 for s in CoreTopology(r['darts']).stars))
    code = ico['darts']
    topo = CoreTopology(code)
    vertices = [s[0] for s in topo.stars]
    number = {v:i for i,v in enumerate(vertices)}
    edges = [(number[topo.vid[d]],number[topo.vid[e]]) for d,e in enumerate(topo.twin) if d<e]
    graph = Graph(n=len(vertices),edges=edges)
    assert graph.isomorphic(Graph.Famous('Icosahedron'))
    autos = graph.get_automorphisms_vf2()
    assert len(autos) == 120
    visited = set()
    positive = {}
    independent = []
    for mask in range(4096):
        if mask in visited:
            continue
        subset = [i for i in range(12) if mask & (1<<i)]
        orbit = {sum(1<<g[i] for i in subset) for g in autos}
        assert min(orbit) == mask
        visited.update(orbit)
        contacts = [(vertices[a],vertices[b]) for a,b in edges if a in subset and b in subset]
        rebuilt = clip(code, dict(tips=[vertices[i] for i in subset],contacts=sorted(sorted(e) for e in contacts)))
        key = fingerprint(rebuilt)
        sites = CoreTopology(rebuilt).optional
        if not contacts:
            assert not sites
            independent.append(mask)
        else:
            assert len(sites) == len(contacts)
            positive[mask]=key
    assert len(visited)==4096
    expected={k for k,r in families['core_roots'].items() if r==ico['key']}
    assert len(expected)==len(positive) and set(positive.values())==expected
    return dict(parent=ico['key'],subset_lsb_to_vertex_dart=vertices,
                core_of_subset_orbit=positive,excluded_independent_orbits=independent,
                distinct_cores=len(positive),types=ico['pp_types'],
                by_subset_size=dict(sorted(Counter(k.bit_count() for k in positive).items())))


if __name__=='__main__':
    r=run()
    atomic_json(OUT/'icosahedral-vertex-families.json',r)
    print(r['distinct_cores'],r['types'],r['by_subset_size'],r['excluded_independent_orbits'])
