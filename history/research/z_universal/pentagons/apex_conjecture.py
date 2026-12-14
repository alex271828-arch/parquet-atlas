"""Combinatorial test of the conjecture in apex_conjecture.tex.

Run from the CRP root with Python 3.10, assertions on. Reads the recorded
pass Z maps. Does not assume a list of allowed stars or augmentation sites.
"""
from collections import Counter, defaultdict
import gzip
import json

from ten import SOURCE, canonical, contract, edges, model, prescription, stars


def cut(faces, apices):
    """Return the map after the predicted pyramid cuts, using the common
    midpoint for both ends of each doubled edge. Orientation is inherited.
    """
    rim = {u: {} for u in apices}
    middle = {}
    out = []
    new = max(x for v, _ in faces for x in v) + 1

    def point(u, v):
        if v not in apices:
            return v
        e = tuple(sorted((u, v)))
        return middle.setdefault(e, new + len(middle))

    for v, w in faces:
        k = sum(x in apices for x in v)
        if len(v) == 5:
            assert k == 0
            out.append((v, w))
            continue
        if len(v) == 3:
            assert k in (0, 1, 3)
        else:
            assert k == (1 if w[0] == w[2] else 2)
        for i, x in enumerate(v):
            if x in apices:
                assert w[i] == 3
                a, b = point(x, v[i - 1]), point(x, v[(i + 1) % len(v)])
                assert b not in rim[x]
                rim[x][b] = a
        if len(v) == 3 and k == 1:
            continue
        triangle = []
        for i, x in enumerate(v):
            if x not in apices:
                triangle.append(x)
            elif v[i - 1] in apices:
                triangle.append(point(x, v[i - 1]))
        assert len(set(triangle)) == len(triangle) == 3
        out.append((triangle, [3] * 3))

    caps = []
    for u, successor in rim.items():
        assert len(successor) == 5
        cycle = [min(successor)]
        for _ in range(4):
            cycle.append(successor[cycle[-1]])
        assert len(set(cycle)) == 5 and successor[cycle[-1]] == cycle[0]
        caps.append(cycle)
        out.append((cycle, [5] * 5))
    seams = [e for cycle in caps for e in edges(cycle)]
    assert len(set(seams)) == len(seams)
    assert sum(len(v) == 5 for v, _ in out) == 12
    return out


def check_rectangles(faces, strip=False):
    n = 3 if strip else 10
    rects = [set(edges(v)) for v, w in faces if 4 in w]
    assert len(rects) == n
    graph = {i: {j for j in range(n) if j != i and rects[i] & rects[j]}
             for i in range(n)}
    assert sorted(map(len, graph.values())) == ([1, 1, 2] if strip else [2] * n)
    seen = {0}
    for _ in range(n):
        seen |= set.union(*(graph[i] for i in seen))
    assert len(seen) == n


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    bases = {canonical(f): label for label, f in [
        ('Dodecahedron', model(False, 1)),
        ('Icosidodecahedron', model(True, 0)),
        ('J34', model(True, 1)),
        ('J48', model(True, 0, True))]}
    with gzip.open(SOURCE) as f:
        catalogue = json.load(f)['types']
    by_p = defaultdict(Counter)
    parents = defaultdict(set)
    strip_parents = set()
    for t in catalogue.values():
        fs = t['faces']
        p = sum(len(v) == 5 for v, w in fs)
        assert p == t['pentagons']
        rect = any(4 in w for _, w in fs)
        link = stars(fs)
        apex = {v for v, s in link.items() if s == '33333'}
        r = by_p[p]
        r['saved'] += 1
        if not rect:
            r['without_R'] += 1
        assert p + len(apex) <= 12
        if p + len(apex) < 12:
            assert p < 8 or rect
            if p == 10:
                check_rectangles(fs, strip=True)
                assert not apex and list(link.values()).count('3346') == 4
                q = contract(fs, prescription(fs, apex))
                new = {v for v, s in stars(q).items() if s == '33333'}
                assert bases[canonical(cut(q, new))] == 'Dodecahedron'
                strip_parents.add(canonical(q))
                r['strip'] += 1
            continue
        r['equal'] += 1
        assert not {'3356', '556'} & set(link.values())
        if rect:
            assert p >= 11
            check_rectangles(fs)
            r['equal_R'] += 1
        lengths = prescription(fs, apex)
        assert not any(not h and (apex & set(e)) for e, h in lengths.items())
        for v, w in fs:
            k = sum(x in apex for x in v)
            if len(v) == 3:
                assert k in (0, 1, 3)
            elif len(v) == 4:
                if w[0] == w[2]:
                    assert k == int(4 not in w)
                else:
                    assert k in (0, 2)
        q = contract(fs, lengths)
        assert {v for v, s in stars(q).items() if s == '33333'} == apex
        base = bases[canonical(cut(q, apex))]
        r[base] += 1
        parents[p].add(canonical(q))
    rows = {p: dict(parents=len(parents[p]), **r) for p, r in sorted(by_p.items(), reverse=True)}
    report = dict(rows=rows, tested=sum(r['equal'] for r in by_p.values()),
                  parents=sum(map(len, parents.values())), strip_parents=len(strip_parents))
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
