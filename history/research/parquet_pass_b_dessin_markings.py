"""Compute Galois conjugation of marked vertex sets on Klein's rational icosahedron.

Use the project labels N, ABCDE, abcde, S and the primitive fifth root with
argument 2*pi/5. In Duke, "Continued fractions and modular functions", section
5, the vertices form the pole fibre of J at 0, infinity, and the ten roots
of z^10 + 11*z^5 - 1. For the clean dessin with vertices over zero one may
take the rational Belyi map 1728/J. These two normalizations have the same
deck transformations and the same marked points.
"""
from collections import Counter, defaultdict

from sympy import QQ, isprime

from parquet_pass_b_connected_contacts import LABELS, cards, graph_key, host_graph
from parquet_pass_b_connected_cut_pairs import families as core_families
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry import CoreTopology, _cycles


def vertex_coordinates(z, field):
    phi = field.one + z + z**4
    inner = [z**i / phi for i in range(5)]
    outer = [-phi * z**((i - 2) % 5) for i in range(5)]
    return [field.zero, *inner, *outer, None]  # None denotes infinity.


def cyclotomic_action(host):
    field = QQ.cyclotomic_field(5)
    z = field.unit
    points, images, conjugates = (vertex_coordinates(z**k, field) for k in (1, 2, 4))
    finite = [p for p in points if p is not None]
    assert len(set(finite)) == 11
    assert all(p * (p**10 + 11 * p**5 - field.one) == field.zero for p in finite)

    # Stereographic squared chord distances check the atlas labelling, including
    # the offset between the upper and lower pentagons, in exact arithmetic.
    phi = field.one + z + z**4
    near = 4 * field.one / (field.one + phi**2)
    squared_distances = [field.zero, near, 4 * field.one - near, 4 * field.one]
    for i, row in enumerate(host.distances()):
        for j in range(i + 1, 12):
            p, q = points[i], points[j]
            pbar, qbar = conjugates[i], conjugates[j]
            if q is None:
                chord = 4 * field.one / (field.one + p * pbar)
            else:
                chord = 4 * (p - q) * (pbar - qbar) / ((field.one + p*pbar) * (field.one + q*qbar))
            assert chord == squared_distances[row[j]]
    sigma = tuple(points.index(q) for q in images)
    assert all(points[sigma[sigma[i]]] == conjugates[i] for i in range(12))
    distances = host.distances()
    assert all(distances[sigma[i]][sigma[j]] == (0, 2, 1, 3)[distances[i][j]]
               for i in range(12) for j in range(12))
    return sigma


def rotations(host, symmetries):
    triangles = []
    for i in range(5):
        u, v, l, m = 1 + i, 1 + (i + 1) % 5, 6 + i, 6 + (i + 1) % 5
        triangles.extend(((0, u, v), (v, u, l), (v, l, m), (11, m, l)))
    assert {frozenset(t) for t in triangles} == {frozenset(t) for t in host.cliques(min=3, max=3)}
    oriented = {t[j:] + t[:j] for t in triangles for j in range(3)}
    return [p for p in symmetries if (p[0], p[1], p[2]) in oriented]


def vertices(mask):
    return [v for v in range(12) if mask & (1 << v)]


def image(mask, permutation):
    return sum(1 << permutation[v] for v in vertices(mask))


def marking_orbits(symmetries, sigma):
    representatives = {}
    for mask in range(1 << 12):
        if mask not in representatives:
            for p in symmetries:
                representatives[image(mask, p)] = mask
    conjugate = {x: representatives[image(x, sigma)] for x in set(representatives.values())}
    assert all(conjugate[r] == representatives[image(x, sigma)] for x, r in representatives.items())
    cycles = []
    seen = set()
    for x in sorted(conjugate):
        if x in seen:
            continue
        cycle = [x]
        y = conjugate[x]
        while y != x:
            cycle.append(y)
            y = conjugate[y]
        seen.update(cycle)
        cycles.append(cycle)
    return cycles


def passport(code):
    topology = CoreTopology(code)
    return (tuple(sorted(map(len, topology.stars))), len(code)//2,
            tuple(sorted(map(len, topology.faces))))


def certify_symmetric(code):
    """Check two-transitivity, Jordan's prime-cycle criterion and odd parity."""
    d = len(code)
    _, f, t = zip(*code)
    orbit = {(0, 1)}
    pending = [(0, 1)]
    while pending:
        i, j = pending.pop()
        for g in (f, t):
            pair = g[i], g[j]
            if pair not in orbit:
                orbit.add(pair)
                pending.append(pair)
    assert len(orbit) == d*(d-1)
    assert any((d - len(_cycles(g))) % 2 for g in (f, t))
    # If only one cycle has length divisible by p, and that length is p,
    # raising the word to the lcm of the other lengths isolates a p-cycle.
    for word in ('ft', 'fft', 'ffft', 'fftft', 'ffftft'):
        p = tuple(range(d))
        for letter in word:
            g = f if letter == 'f' else t
            p = tuple(g[i] for i in p)
        lengths = [len(cycle) for cycle in _cycles(p)]
        if any(isprime(k) and k <= d-3 and sum(j % k == 0 for j in lengths) == 1 for k in lengths):
            return
    raise AssertionError("No prime-cycle witness")


def run():
    host = host_graph()
    sigma = cyclotomic_action(host)
    all_symmetries = host.get_automorphisms_vf2()
    proper = rotations(host, all_symmetries)
    assert (len(proper), len(all_symmetries)) == (60, 120)
    oriented = marking_orbits(proper, sigma)
    assert Counter(map(len, oriented)) == {1: 18, 2: 25, 4: 7}
    unoriented = marking_orbits(all_symmetries, sigma)
    assert Counter(map(len, unoriented)) == {1: 18, 2: 32}

    families = {}
    counts = {}
    for _, subset, _, _, _, size in cards():
        name = ''.join(LABELS[i] for i in subset)
        families[graph_key(host.induced_subgraph(subset))] = name
        counts[name] = size

    partners = defaultdict(list)
    pairs = []
    fixed = mixed = 0
    for cycle in unoriented:
        names = []
        for mask in cycle:
            g = host.induced_subgraph(vertices(mask))
            name = families[graph_key(g)] if g.vcount() >= 2 and g.is_connected() else None
            names.append(name)
        if len(names) == 1:
            if names[0] is not None:
                fixed += 1
                partners[names[0]].append(names[0])
        else:
            a, b = names
            if a is not None:
                partners[a].append(b)
            if b is not None:
                partners[b].append(a)
            if a is not None and b is not None:
                pairs.append(tuple(sorted((a, b))))
            elif a is not None or b is not None:
                mixed += 1
    assert len(partners) == 56 and (fixed, len(pairs), mixed) == (11, 18, 12)
    assert sorted(k for k, vs in partners.items() if len(vs) > 1) == ['NACa', 'NACac', 'NACacS']
    assert partners['NABCDE'] == [None] and partners['NACab'] == ['NACab']
    assert ('NABCDEa', 'NABDbce') in pairs and (counts['NABCDEa'], counts['NABDbce']) == (10, 4)
    same = {pair for pair in pairs if counts[pair[0]] == counts[pair[1]]}
    assert same == {('NABCDde', 'NABDbcd'), ('NABCDEabd', 'NABCDEacS')}
    # A clean core dessin has one edge for every original dart. Degree is
    # therefore len(code), before any angle labels are added to the dessin.
    core_maps, _, _ = core_families()
    for a, b in same:
        assert {len(c) for c in core_maps[a]}.isdisjoint(len(c) for c in core_maps[b])
    surviving = {}
    for a, b in pairs:
        left = defaultdict(list)
        for c in core_maps[a]:
            left[passport(c)].append(c)
        candidates = [(p, q) for q in core_maps[b] for p in left[passport(q)]]
        if candidates:
            surviving[a, b] = candidates
    assert set(surviving) == {('NABCcdS', 'NABCcde')}
    candidates = next(iter(surviving.values()))
    assert Counter(len(p) for p, q in candidates) == {112: 1, 118: 6, 124: 4}
    unlabelled = {}
    for code in {c for pair in candidates for c in pair}:
        _, f, t = zip(*code)
        unlabelled[code] = canonical([3]*len(code), f, t)
        certify_symmetric(code)
    assert all(unlabelled[p] != unlabelled[q] for p, q in candidates)
    print('All markings modulo rotations: 96; arithmetic orbits by length:', dict(sorted(Counter(map(len, oriented)).items())))
    print('All markings modulo full symmetry: 82; arithmetic orbits by length:', dict(sorted(Counter(map(len, unoriented)).items())))
    print('Connected host markings modulo full symmetry: 11 fixed, 18 conjugate pairs, 12 with a disconnected conjugate.')
    for a, b in sorted(pairs):
        print(f'{a:12s} {counts[a]:3d}  <->  {b:12s} {counts[b]:3d}')
    for a, b in sorted(same):
        print(a, sorted(map(len, core_maps[a])), b, sorted(map(len, core_maps[b])))
    print('Only NABCcdS / NABCcde has compatible core passports, with 11 cross-pairs.')
    print('Their monodromy is the full symmetric group in degrees 112, 118 and 124.')


if __name__ == '__main__':
    run()
