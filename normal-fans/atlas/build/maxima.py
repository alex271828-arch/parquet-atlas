"""Build the family, symmetry and domino indexes for the 141 maximal fans.

Run after catalogue.py. Python 3.10+, standard library.
The comparison drawings use a common coordinate frame within each domino
component. The original assembly geometry and its edge numbering stay intact.
"""
from base64 import b64decode
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
from math import atan2, tau
from pathlib import Path
import zlib

from hosts import OUT, cross, dot, unit

DATA = Path(__file__).resolve().parents[1] / 'site/data'
SEEDS = OUT / 'pp-seeds'
ROOTS = [43, 40, 21, 62, 63, 64, 107, 108, 109, 110]


# From the maximal fan order verification.
def cycles(p):
    assert sorted(p)==list(range(len(p)))
    seen=set()
    for i in range(len(p)):
        if i in seen:continue
        row=[];d=i
        while d not in seen:
            seen.add(d);row.append(d);d=p[d]
        assert d==i
        yield row


def canonical(c):
    k,n,o=zip(*c)
    p=[0]*len(c)
    for i,d in enumerate(n):p[d]=i
    rev=[n[o[p[d]]] for d in range(len(c))]
    def label(next_,opp,root):
        nums={root:0};q=[root];rows=[]
        for i in q:
            a,b=next_[i],opp[i]
            for j in (a,b):
                if j not in nums:nums[j]=len(q);q.append(j)
            rows.append((k[i],nums[a],nums[b]))
        assert len(rows)==len(c)
        return tuple(rows)
    # Left- and right-handed flags, with the sector ending at the outgoing ray.
    forms=Counter(label(a,b,d) for d,t in enumerate(k) if t==min(k) for a,b in ((n,o),(p,rev)))
    assert len(set(forms.values()))==1
    first=min(forms)
    return first,forms[first]


def table(name):
    with (SEEDS / name).open(newline='') as f:
        return list(csv.DictReader(f))


def number(name):
    index = int(name[1:])
    assert name == f'M{index:03}' and 1 <= index <= 141
    return index


def sites(host, darts):
    """Find adjacent pairs of complete pentagons, ordered by their centres."""
    k, n, o = zip(*darts)
    stars = list(cycles(n))
    node = {d: i for i, star in enumerate(stars) for d in star}
    edges = {tuple(sorted((node[d], node[b]))) for d, b in enumerate(o)}
    assert edges == {tuple(sorted(host['edges'][j][:2])) for j in host['active']}
    full = {i for i, star in enumerate(stars) if all(k[d] == 5 for d in star)}
    for face in cycles([n[b] for b in o]):
        if sorted(k[d] for d in face) != [5, 6, 6]:
            full.difference_update(node[d] for d in face)
    neighbors = [{node[o[d]] for d in star} for star in stars]
    pairs = [(i, j) for i, j in combinations(sorted(full), 2)
             if len(neighbors[i] & neighbors[j]) == 2]
    return edges, neighbors, pairs


def camera(points, pairs, root):
    """Point towards the available placements. Keep the central pair upright on M043."""
    ends = [u for edge in pairs for u in edge]
    axis = unit([sum(points[i][j] for i in ends) for j in range(3)])
    if root == 43:
        a, b = [i for i, degree in Counter(ends).items() if degree == 3]
        up = unit([x - y for x, y in zip(points[a], points[b])])
    else:
        j = min(range(3), key=lambda i: abs(axis[i]))
        up = unit(cross(axis, [int(i == j) for i in range(3)]))
    right = cross(up, axis)
    return [[dot(p, a) for a in (right, up, axis)] for p in points]


def draw(points, edges, neighbors, matching):
    # Each pair replaces ten spokes by two medians. Its shared wall survives
    # as two shorter arcs. Neither half of that wall is a new median.
    xyz = points.copy()
    removed, added, split, halves = set(), set(), set(), set()
    for i, j in matching:
        midpoint = len(xyz)
        xyz.append(unit([a + b for a, b in zip(points[i], points[j])]))
        u, v = sorted(neighbors[i] & neighbors[j])
        split.add((u, v))
        halves.update([(u, midpoint), (v, midpoint)])
        for center in (i, j):
            removed.update(tuple(sorted((center, a))) for a in neighbors[center])
            opposite, = neighbors[center] - neighbors[u] - neighbors[v] - {u, v}
            added.add((opposite, midpoint))
    assert len(removed) == 10 * len(matching) and len(added) == 2 * len(matching)
    assert split <= edges and removed <= edges
    walls = (edges - removed - split) | halves | added
    # Normalize signed zeros so minor roundoff cannot change the JS bytes.
    return dict(xyz=[[round(t, 6) or 0.0 for t in p] for p in xyz], e=sorted(walls),
                removed=sorted(removed), added=sorted(added), depth=len(matching))


def angular_map(xyz, edges):
    """Recover the labelled directed edges directly from the exported geometry."""
    points = list(map(unit, xyz))
    neighbors = defaultdict(list)
    for i, j in edges:
        neighbors[i].append(j)
        neighbors[j].append(i)
    labels = {}
    successor = {}
    for i, ring in neighbors.items():
        axis = points[i]
        rays = {j: unit(cross(axis, points[j])) for j in ring}
        first = rays[ring[0]]
        angles = {j: atan2(dot(axis, cross(first, v)), dot(first, v)) for j, v in rays.items()}
        ring.sort(key=angles.get)
        for a, b in zip(ring[-1:] + ring[:-1], ring):
            angle = (angles[b] - angles[a]) % tau
            k = round(tau / angle)
            assert 3 <= k <= 20 and abs(angle - tau / k) < 0.0001
            labels[i, b] = k
            successor[i, a] = i, b
    ids = {edge: j for j, edge in enumerate(labels)}
    return [(labels[e], ids[successor[e]], ids[e[::-1]]) for e in ids]


def check_step(before, after):
    """Check one insertion using actual coordinates, independent of midpoint numbering."""
    def arcs(drawing, key):
        xyz = drawing['xyz']
        return {tuple(sorted((tuple(xyz[a]), tuple(xyz[b])))) for a, b in drawing[key]}

    assert after['depth'] == before['depth'] + 1
    spokes = arcs(after, 'removed') - arcs(before, 'removed')
    medians = arcs(after, 'added') - arcs(before, 'added')
    assert len(spokes) == 10 and len(medians) == 2
    assert arcs(before, 'removed') <= arcs(after, 'removed')
    assert arcs(before, 'added') <= arcs(after, 'added')
    # The original common side becomes two halves. All other walls stay put.
    gone = arcs(before, 'e') - arcs(after, 'e')
    new = arcs(after, 'e') - arcs(before, 'e')
    assert spokes < gone and len(gone) == 11
    assert medians < new and len(new) == 4


def variants(placed, neighbors):
    """Retain just the placements reachable from the default views by direct moves.

    A fan may occur at several matchings related by a symmetry of the root.
    Every placement needs a single-step link to each neighboring fan. Prefer a
    placement already retained, starting with the default (variant zero).
    """
    options = defaultdict(lambda: defaultdict(list))
    choices = defaultdict(list)
    ids = {}
    for match, (fan, drawing) in placed.items():
        if not choices[fan]:
            choices[fan].append(drawing)
            ids[match] = 0
        for pair in sorted(match):
            parent = match - {pair}
            previous, other = placed[parent]
            check_step(other, drawing)
            options[match][previous].append(parent)
            options[parent][fan].append(match)
    todo = list(ids)
    for match in todo:
        fan, drawing = placed[match]
        assert options[match].keys() == neighbors[fan]
        drawing['moves'] = {}
        for target, candidates in sorted(options[match].items()):
            dest = min(candidates, key=lambda m: ids.get(m, len(placed)))
            assert len(match ^ dest) == 1 and placed[dest][0] == target
            if dest not in ids:
                ids[dest] = len(choices[target])
                choices[target].append(placed[dest][1])
                todo.append(dest)
            drawing['moves'][target] = ids[dest]
    return {fan: dict(models[0], variants=models[1:]) for fan, models in choices.items()}


def dominoes(hosts, maps, names):
    rows = table('motifs/arrows.csv')
    arrows = [[number(r['from_fan']), number(r['to_fan'])] for r in rows]
    components = defaultdict(set)
    adjacent = defaultdict(set)
    for row, edge in zip(rows, arrows):
        components[number(row['component_root'])].update(edge)
        a, b = edge
        adjacent[a].add(b)
        adjacent[b].add(a)
    assert set(components) == set(ROOTS)
    drawings, links = {}, set()
    for root in ROOTS:
        key = f'M{root:03}'
        edges, neighbors, pairs = sites(hosts[key], maps[key])
        points = camera(hosts[key]['normals'], pairs, root)
        placed = {}
        # Enumerate by size so every immediate predecessor is already known.
        # Symmetric placements keep their first representative in this order.
        for size in range(len(set().union(*pairs)) // 2 + 1):
            for match in combinations(pairs, size):
                if len({u for e in match for u in e}) != 2 * size:
                    continue
                model = draw(points, edges, neighbors, match)
                darts = angular_map(model['xyz'], model['e'])
                name = names.get(canonical(darts)[0])
                if not name:
                    # Both perfect matchings of M043 fail positive equilibrium.
                    assert root == 43 and size == 2
                    continue
                index = number(name)
                assert index in components[root]
                assert len(darts) == 2 * hosts[name]['stats'][1]
                placed[frozenset(match)] = index, dict(model, root=root)
                for pair in match:
                    links.add((placed[frozenset(match) - {pair}][0], index))
        group = variants(placed, adjacent)
        assert group.keys() == components[root]
        drawings.update(group)
    assert len(drawings) == 78 and len(arrows) == len(links) == 112
    assert links == set(map(tuple, arrows))
    for row, (a, b) in zip(rows, arrows):
        assert drawings[a]['root'] == number(row['component_root']) == drawings[b]['root']
        assert drawings[a]['depth'] == int(row['dominoes_before']) == drawings[b]['depth'] - 1
    return drawings, arrows


def symmetry(domain):
    if not domain:
        return 0  # asymmetric
    if domain == 'hemisphere':
        return 1
    if domain.startswith('lune '):
        return 2
    if 'triangle' in domain:
        return 3
    assert domain == 'rotations'
    return 4


def main():
    source = (DATA / 'hosts.js').read_text().strip()
    assert source.startswith("window.PPHosts='") and source.endswith("';")
    hosts = json.loads(zlib.decompress(b64decode(source.split("'")[1], validate=True)))
    maps = json.loads((SEEDS / 'order/witnesses.json').read_text())['hosts']
    assert maps.keys() == hosts.keys() and len(maps) == 141
    identities = {name: canonical(c) for name, c in maps.items()}
    names = {key: name for name, (key, _) in identities.items()}
    assert len(names) == 141
    drawings, arrows = dominoes(hosts, maps, names)
    domains = {r['fan']: r for r in table('motifs/symmetry/domains.csv')}
    belts = {r['maximum']: r['necklace'] for r in table('generators/belt/necklaces.csv')}
    caps = {r['maximum']: r['construction'] for r in table('motifs/polar/labels.csv')}
    cuts = json.loads((SEEDS / 'motifs/twin/named.json').read_text())
    # Keep the family order used by the picker. Entries occur in every
    # construction they belong to. The six intersections are intentional.
    families = [
        list(map(number, belts)), list(map(number, caps)), list(map(number, cuts)),
        [120, 131, 121, 132, 122, 133, 134, 135],  # independent exchanges
        [4, 5, 6, 8, 9, 10, 11, 7],             # reflected lunes and fork
        [32, 33, 34, 37], [1, 2, 3], [12, 29], [140, 141],
    ]
    assert list(map(len, families)) == [81, 25, 14, 8, 8, 4, 3, 2, 2]
    assert Counter(i for f in families for i in f) == Counter(range(1, 142)) + Counter(
        [34, 111, 123, 126, 128, 132])
    assert {i for i, d in drawings.items() if d['root'] in ROOTS[2:]} == (
        set(families[0]) - {16, 28, 90, 111, 123, 126, 128, 132})
    indecomposable = [number(r['fan']) for r in table('indecomposable/symmetries.csv')]
    assert indecomposable == [4, 5, 6, 8, 9, 10, 11, 12, 29, 119, 120, 131, 140, 141]
    records = {}
    for name, host in sorted(hosts.items()):
        i = number(name)
        d = domains.get(name, {})
        cut = cuts.get(name, {})
        order = int(d.get('group_order', 1))
        assert order == identities[name][1]
        assert host['code'] == name and host['stats'][0] == int(d.get('chambers', host['stats'][0]))
        records[i] = dict(sym=symmetry(d.get('mirror_domain')), order=order,
                          mirrors=int(d.get('mirrors', 0)),
                          orbits=int(d.get('full_group_chamber_orbits', host['stats'][0])),
                          b=belts.get(name, ''), polar=caps.get(name, ''),
                          fr=cut.get('frames', 0), cuts=len(cut.get('centres', [])),
                          f=[j for j, members in enumerate(families) if i in members],
                          **drawings.get(i, {}))
    assert Counter(r['sym'] for r in records.values()) == {0: 50, 1: 34, 2: 40, 3: 9, 4: 8}
    data = dict(x=records, f=families, roots=ROOTS, ind=indecomposable, arrows=arrows)
    (DATA / 'maxima.js').write_text('window.PPMaxima=' + json.dumps(data, separators=(',', ':')) + ';\n')
    extra = sum(len(d['variants']) for d in drawings.values())
    print('Verified 141 maxima, 9 families, 6 overlaps, 14 indecomposable fans, '
          f'78 aligned drawings with {extra} alternate placements and 112 domino moves.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for the maxima checks')
    main()
