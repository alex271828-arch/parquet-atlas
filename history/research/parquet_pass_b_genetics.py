"""Build and replay a compact construction tree for the 6,373 ordinary cores.

The replay command uses only the founder maps and recorded local operations.
The named command constructs the icosahedral and two-rotunda families without
any list of admissible core IDs. Audit compares full canonical maps to the census.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from igraph import Graph

from parquet_pass_b_birotunda_cores import decorated_seam, seam_orbit, whole_belt
from parquet_pass_b_cap_parents import grow as attach_cap
from parquet_pass_b_ridge_parents import grow as grow_ridge
from parquet_pass_b_vertex_parents import OUT, clip, simple_pass
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_core_geometry import CoreTopology, _cycles
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint

BOOK = OUT / 'core-constructions.json.gz'
SOURCES = ('vertex-parent-families', 'ridge-parent-families', 'cap-vertex-parent-families',
           'cap-ridge-parent-families', 'diagonal-parent-families', 'cap-diagonal-parent-families')


def darts(raw):
    return tuple(map(tuple, raw))


def read_gz(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def pack(path, data):
    raw = json.dumps(data, separators=(',', ':')).encode()
    path.write_bytes(gzip.compress(raw, mtime=0))


def build():
    sources = {}
    founders = {}
    parents = defaultdict(dict)

    def read(name):
        raw = (OUT / (name + '.json')).read_bytes()
        sources[name] = sha256(raw).hexdigest()
        return json.loads(raw)

    for name in SOURCES:
        doc = read(name)
        for record in doc['roots']:
            key, code = record['key'], darts(record['darts'])
            assert founders.setdefault(key, code) == code and fingerprint(code) == key
        for child, record in doc['parent_of'].items():
            parent = record['parent']
            recipe = {k: v for k, v in record.items() if k != 'parent'}
            recipe.setdefault('move', 'clip')
            parents[child].setdefault(parent, recipe)
    for child, options in read('ridge-core-arrows')['child_to_parent'].items():
        for parent, recipe in options.items():
            parents[child].setdefault(parent, recipe)
    census = read('ordinary-core-union')['fibers']

    @cache
    def terminals(key):
        if key not in parents:
            assert key in founders
            return frozenset((key,))
        return frozenset().union(*(terminals(p) for p in parents[key]))

    descendants = defaultdict(set)
    for target in census:
        for base in terminals(target):
            descendants[base].add(target)
    # Cover target maps with reachable starting maps. This chooses one tree from
    # the certified reductions and makes no minimality claim.
    pending = set(census)
    order = {}
    while pending:
        uid = min(descendants, key=lambda k: (-len(descendants[k] & pending), len(founders[k]), k))
        assert descendants[uid] & pending
        pending -= descendants[uid]
        order[uid] = len(order)

    @cache
    def address(key):
        if key not in parents:
            return (order.get(key, len(order)), 0, None)
        return min((address(p)[0], address(p)[1] + 1, p) for p in parents[key])

    steps = {}
    for target in census:
        key = target
        while key not in order and key not in steps:
            parent = address(key)[2]
            assert parent is not None
            steps[key] = dict(parent=parent, **parents[key][parent])
            key = parent
    return dict(format='1', scope='Unmarked ordinary cores outside the dodecahedral chapter of pass B.',
                founders={k: founders[k] for k in sorted(order)}, steps=dict(sorted(steps.items())),
                targets=sorted(census), sources_sha256=sources)


def replay(book):
    maps = {k: darts(v) for k, v in book['founders'].items()}
    traces = {k: (k, 0) for k in maps}
    for key, code in maps.items():
        assert fingerprint(code) == key

    def regenerate(key):
        if key in maps:
            return maps[key]
        rule = book['steps'][key]
        parent = regenerate(rule['parent'])
        child = (attach_cap if rule['move'] == 'cap' else grow_ridge)(parent, rule)
        def size(code):
            return (len(_cycles([d[1] for d in code])), len(code))
        assert size(parent) < size(child) and fingerprint(child) == key
        root, depth = traces[rule['parent']]
        traces[key] = root, depth + 1
        maps[key] = child
        return child

    output = {key: regenerate(key) for key in book['targets']}
    assert maps.keys() == (book['founders'].keys() | book['steps'].keys())
    return output, traces


def named():
    # A regular icosahedron specified by its twenty triangle boundaries.
    graph = Graph.Famous('Icosahedron')
    triangles = graph.cliques(min=3, max=3)
    assert len(triangles) == 20
    base = map_code([(tuple(f), (3, 3, 3)) for f in triangles], None)
    topo = CoreTopology(base)
    tips = [s[0] for s in topo.stars]
    number = {v: i for i, v in enumerate(tips)}
    edges = [(number[topo.vid[d]], number[topo.vid[q]]) for d, q in enumerate(topo.twin) if d < q]
    autos = Graph(n=12, edges=edges).get_automorphisms_vf2()
    visited, ico = set(), {}
    for m in range(1 << 12):
        if m in visited:
            continue
        selected = [i for i in range(12) if m >> i & 1]
        visited.update(sum(1 << g[i] for i in selected) for g in autos)
        met = [sorted((tips[a], tips[b])) for a, b in edges if a in selected and b in selected]
        if met:
            c = clip(base, dict(tips=[tips[i] for i in selected], contacts=met))
            key = fingerprint(c)
            assert key not in ico
            ico[key] = c
    prototypes = {}
    for s in product(range(3), repeat=5):
        if s != seam_orbit(s):
            continue
        c = map_code(decorated_seam(s), None)
        prototypes[fingerprint(c)] = c
    assert len(prototypes) == 22
    for kind, phase in (('rectangles', 0), ('rectangles', 1), ('trapezoids', 1), ('antiprism', 0)):
        c = map_code(whole_belt(kind, phase), None)
        prototypes[fingerprint(c)] = c
    rotunda, bases = {}, set()
    for code in prototypes.values():
        parent, _ = simple_pass(code, (5,))
        assert simple_pass(parent, (5,))[0] == parent
        bases.add(fingerprint(parent))
        t = CoreTopology(parent)
        tips = [s[0] for s in t.stars if all(t.label[d] == 3 for d in s)]
        assert all(len(s) == 5 for s in t.stars if s[0] in tips)
        family = {}
        for n in range(len(tips) + 1):
            for selected in combinations(tips, n):
                opened = clip(parent, dict(tips=selected, contacts=[]))
                c, _ = contract(opened)
                family[fingerprint(c)] = c
        assert not rotunda.keys() & family.keys()
        rotunda.update(family)
    assert len(bases) == len(prototypes) == 26 and prototypes.keys() <= rotunda.keys()
    assert not ico.keys() & rotunda.keys()
    return dict(icosahedron=ico, paired_rotundas=rotunda), prototypes


def audit(book):
    outputs, traces = replay(book)
    reference = read_gz(OUT / 'residual-core-codes.json.gz')
    assert outputs.keys() == reference.keys()
    assert all(code == darts(reference[k]) for k, code in outputs.items())
    weights = json.loads((OUT / 'ordinary-core-union.json').read_bytes())['fibers']
    families, prototypes = named()
    for family in families.values():
        assert all(outputs[k] == code for k, code in family.items())
    named_keys = set.union(*(set(group) for group in families.values()))
    branch = json.loads((OUT / 'contact-atlas.json').read_bytes())['classes']
    wheels, = (r for r in branch if r['component_names'] == ['pentagonal wheel'] * 2)
    assert prototypes.keys() == set(wheels['cores'])
    incidence = {
        name: Counter(r['components'] for r in branch if keys.intersection(r['cores']))
        for name, keys in ((tag, set(group)) for tag, group in {**families, 'union': named_keys}.items())
    }
    assert incidence['union'] == {1: 56, 2: 44}
    tetra = map_code([(f, (3, 3, 3)) for f in combinations(range(4), 3)], None)
    pair = [s[0] for s in CoreTopology(tetra).stars][:2]
    witness = clip(tetra, dict(tips=pair, contacts=[]))
    empty, = (r for r in branch if not r['sites'])
    witness_id = fingerprint(witness)
    assert witness_id in empty['cores'] and outputs[witness_id] == witness
    expected_wheels = json.loads((OUT / 'double-wheel-vertex-families.json').read_bytes())
    assert families['paired_rotundas'].keys() == set.union(*(set(r['choices']) for r in expected_wheels['families'].values()))
    expected_ico = json.loads((OUT / 'icosahedral-vertex-families.json').read_bytes())
    assert families['icosahedron'].keys() == set(expected_ico['core_of_subset_orbit'].values())
    def size(keys):
        return dict(cores=len(keys), pp_types=sum(weights[k]['types'] for k in keys))
    counts = Counter(traces[k][1] for k in outputs)
    return dict(verified_full_canonical_map_equality=True, total=size(outputs),
                founder_count=len(book['founders']), steps=len(book['steps']),
                operations=dict(Counter(r['move'] for r in book['steps'].values())),
                steps_per_target=dict(sorted(counts.items())),
                named_families={k: size(v) for k, v in families.items()}, named_union=size(named_keys),
                outside_named=size(outputs.keys()-named_keys), wheel_prototypes=size(prototypes),
                contact_shapes_by_components={k: dict(v) for k, v in incidence.items()},
                empty_contact_example=dict(construction='Shallow cuts at two vertices of a tetrahedron.',
                                           core=witness_id, pp_types=weights[witness_id]['types']),
                book_sha256=sha256(BOOK.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('build', 'replay', 'named', 'audit', 'show'))
    parser.add_argument('prefix', nargs='?', help='target core digest or unique prefix for show')
    parser.add_argument('--output', type=Path, help='write constructed canonical maps as gzipped JSON')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    if args.action == 'build':
        pack(BOOK, build())
    if args.action in ('build', 'audit'):
        summary = audit(read_gz(BOOK))
        atomic_json(OUT / 'core-genetics.json', summary)
        print(json.dumps(summary, indent=2))
    elif args.action == 'show':
        book = read_gz(BOOK)
        hits = [k for k in book['targets'] if args.prefix and k.startswith(args.prefix)]
        if len(hits) != 1:
            parser.error(f'Please specify a unique core prefix ({len(hits)} matches)')
        key = hits[0]
        steps = []
        while key not in book['founders']:
            rule = book['steps'][key]
            steps.append(dict(result=key, **rule))
            key = rule['parent']
        print(json.dumps(dict(founder=key, canonical_darts=book['founders'][key],
                              steps=list(reversed(steps))), indent=2))
    else:
        if args.action == 'named':
            groups, _ = named()
            maps = {k: c for g in groups.values() for k, c in g.items()}
        else:
            maps, _ = replay(read_gz(BOOK))
        if args.output:
            pack(args.output, maps)
        print(f'{len(maps):,} distinct core maps constructed.')


if __name__ == '__main__':
    main()
