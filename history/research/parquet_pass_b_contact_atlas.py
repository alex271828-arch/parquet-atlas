"""Index unmarked ordinary cores by their pentagon contacts and verify icosahedral embeddings."""
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
import gzip
import json

import igraph

from parquet_pass_b_contact_graphs import canonical
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import DATA, atomic_json, fingerprint

OUT = DATA / 'parquet-pass-b-union'


def shape(graph):
    if not graph.vcount():
        return (0, ())
    return (graph.vcount(), canonical([0] * graph.vcount(), graph.get_edgelist())[0][1])


def induced_shapes(host):
    representatives = {}
    for mask in range(1, 1 << host.vcount()):
        if mask.bit_count() < 2:
            continue
        vertices = [v for v in range(host.vcount()) if mask >> v & 1]
        subgraph = host.induced_subgraph(vertices)
        if subgraph.is_connected():
            representatives.setdefault(shape(subgraph), vertices)
    return representatives


def contact_grammar(classes, host):
    # Enumerating every vertex subset is a second route to the class list.
    connected = induced_shapes(host)
    apex = 0
    antipode, = (j for j, d in enumerate(host.distances(source=apex)[0]) if d == 3)
    wheels = [sorted([v, *host.neighbors(v)]) for v in (apex, antipode)]
    assert set(wheels[0]).isdisjoint(wheels[1]) and len(wheels[0]) == len(wheels[1]) == 6
    caps = [induced_shapes(host.induced_subgraph(v)) for v in wheels]
    assert caps[0].keys() == caps[1].keys()
    names_by_size = {(2, 1): 'edge', (3, 2): 'three-vertex path', (3, 3): 'triangle',
                     (4, 3): 'four-vertex path', (4, 4): 'triangle with a pendant edge',
                     (4, 5): 'diamond', (5, 5): 'pentagon', (5, 7): 'four-vertex path with a hub',
                     (6, 10): 'pentagonal wheel'}
    names = {k: names_by_size[(k[0], len(k[1]))] for k in caps[0]}
    assert len(set(names.values())) == len(names_by_size) == len(names)
    used = set()
    pairs = set()
    census = {}
    for row in classes:
        g = igraph.Graph(n=row['pentagons'], edges=row['canonical_edges'])
        comp = list(g.connected_components())
        assert len(comp) <= 2
        ks = tuple(sorted(shape(g.induced_subgraph(vs)) for vs in comp))
        row['component_names'] = [names.get(k) for k in ks]
        hosts = []
        if len(comp) == 1:
            k, = ks
            used.add(k)
            hosts.append(connected[k])
        if len(comp) == 2:
            pairs.add(ks)
            for i, vs in enumerate(comp):
                k = shape(g.induced_subgraph(vs))
                hosts.append([wheels[i][j] for j in caps[i][k]])
        witness = [None] * g.vcount()
        for vs, face in zip(comp, hosts):
            source = g.induced_subgraph(vs)
            target = host.induced_subgraph(face)
            ok, mapping, _ = source.isomorphic_vf2(target, return_mapping_12=True)
            assert ok
            for j, v in enumerate(vs):
                witness[v] = face[mapping[j]]
            assert {tuple(sorted((witness[vs[i]], witness[vs[j]]))) for i, j in source.get_edgelist()} == {
                tuple(sorted((face[i], face[j]))) for i, j in target.get_edgelist()}
        assert len(set(witness)) == len(witness) and None not in witness
        row['ico_embedding'] = witness
        tally = census.setdefault(len(comp), dict(graphs=0, cores=0, pass_types=0))
        tally['graphs'] += 1
        tally['cores'] += len(row['cores'])
        tally['pass_types'] += row['pass_types']
    assert used == connected.keys() and len(used) == 56
    missing = set(combinations_with_replacement(sorted(caps[0]), 2)) - pairs
    assert len(pairs) == 44 and len(missing) == 1
    a, b = missing.pop()
    assert {names[a], names[b]} == {'triangle', 'triangle with a pendant edge'}
    return dict(connected_induced_icosahedral_shapes=len(connected), tested_icosahedral_subsets=2**12,
                connected_induced_wheel_shapes=len(caps[0]), tested_wheel_subsets=2**6,
                component_names=list(names_by_size.values()), realized_unordered_pairs=len(pairs),
                missing_pair=[names[a], names[b]], by_components=census)


def run():
    sources = {}

    def read(name):
        raw = (OUT / name).read_bytes()
        sources[name] = sha256(raw).hexdigest()
        return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)

    fibers = read('ordinary-core-union.json')
    codes = read('residual-core-codes.json.gz')
    q27 = read('pentagon-contact-graphs.json')
    assert fibers['fibers'].keys() == codes.keys()
    icosahedron = igraph.Graph.Famous('Icosahedron')
    host_edges = {tuple(sorted(edge)) for edge in icosahedron.get_edgelist()}
    groups = {}
    other_labeller = {}
    checks = Counter()
    for uid, code in sorted(codes.items()):
        assert fingerprint(tuple(map(tuple, code))) == uid
        t = CoreTopology(code)
        pairs = [tuple(sorted(p for _, p in site)) for site in t.optional.values()]
        active = sorted({p for pair in pairs for p in pair})
        assert set(active) <= t.pentagons and all(a != b for a, b in pairs)
        index = {p: i for i, p in enumerate(active)}
        edges = [(index[a], index[b]) for a, b in pairs]
        # Subdivide every contact so that a pair of facets with several contacts
        # would retain their multiplicity in the two independent simple-graph labellers.
        n = len(active)
        if edges:
            incidences = [(v, n + j) for j, edge in enumerate(edges) for v in edge]
            (colors, canon), independent = canonical([0] * n + [1] * len(edges), incidences)
            verts = [v for v, c in enumerate(colors) if c == 0]
            names = {v: i for i, v in enumerate(verts)}
            ends = {v: [] for v, c in enumerate(colors) if c == 1}
            for u, v in canon:
                if u in ends:
                    u, v = v, u
                ends[v].append(names[u])
            assert all(len(e) == 2 for e in ends.values())
            key = (n, tuple(sorted(tuple(sorted(e)) for e in ends.values())))
        else:
            key, independent = (0, ()), 'empty'
        assert other_labeller.setdefault(independent, key) == key
        if key not in groups:
            es = key[1]
            graph = igraph.Graph(n=n, edges=es)
            if not n:
                embedding = []
            elif graph.is_simple() and n <= 12 and len(es) <= 30:
                ok, _, assignment = icosahedron.subisomorphic_vf2(graph, return_mapping_21=True)
                embedding = assignment if ok else None
            else:
                embedding = None
            if embedding is not None:
                assert len(set(embedding)) == n
                assert all(tuple(sorted((embedding[a], embedding[b]))) in host_edges for a, b in es)
            groups[key] = dict(pentagons=n, sites=len(edges), canonical_edges=es,
                               components=len(graph.connected_components()), ico_embedding=embedding,
                               simple=graph.is_simple(), cores=[], pass_types=0, q27_types=0)
        block = groups[key]
        w = fibers['fibers'][uid]
        block['cores'].append(uid)
        block['pass_types'] += w['types']
        block['q27_types'] += w['disjoint_counts'].get('Q27', 0)
        checks[(len(t.faces), len(edges))] += 1
    assert len(other_labeller) == len(groups)
    # Verify the Q27 restriction core by core, independently of class ordering.
    find = {uid: key for key, block in groups.items() for uid in block['cores']}
    seen = set()
    for row in q27['classes']:
        keys = {find[uid] for uid in row['cores']}
        assert len(keys) == 1
        key, = keys
        assert key not in seen
        seen.add(key)
        block = groups[key]
        assert block['q27_types'] == row['types']
        assert igraph.Graph(n=key[0], edges=key[1]).isomorphic(
            igraph.Graph(n=row['pentagons'], edges=row['canonical_edges']))
    classes = sorted(groups.values(), key=lambda b: (-b['pass_types'], b['canonical_edges']))
    assert sum(b['pass_types'] for b in classes) == fibers['residual_types']
    assert sum(b['q27_types'] for b in classes) == q27['total_types']
    grammar = contact_grammar(classes, icosahedron)
    return dict(grammar=grammar, scope='All ordinary cores outside the disjoint decorated-dodecahedron chapter. '
                      'Vertices record only pentagons at an eligible opening. Each edge is one site.',
                core_count=len(codes), pass_types=fibers['residual_types'], graph_classes=len(classes),
                icosahedral_classes=sum(b['ico_embedding'] is not None for b in classes),
                simple_classes=sum(b['simple'] for b in classes),
                connected_nonempty_classes=sum(b['components'] == 1 for b in classes),
                q27_classes=len(seen), icosahedron_edges=sorted(host_edges), classes=classes,
                source_sha256=sources)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable certificate assertions')
    result = run()
    atomic_json(OUT / 'contact-atlas.json', result)
    print({key: val for key, val in result.items() if key not in ('classes', 'source_sha256', 'icosahedron_edges')})
