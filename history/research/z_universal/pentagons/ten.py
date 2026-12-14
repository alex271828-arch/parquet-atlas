"""Catalogue experiment for 10, 9, 8 and 7 pentagons. Run from the project root.

The reference maps are generated independently of any known PP. The comparison
uses the saved pass Z catalogue as a control and makes no completeness claim.
"""
from collections import Counter, defaultdict
from itertools import combinations
import gzip
import json

from collapse import canonical
from compare import SOURCE
from identify import model
from matching import choices


def edges(v):
    return [tuple(sorted(pair)) for pair in zip(v, v[1:] + v[:1])]


def stars(faces):
    """Return the cyclic angles at each vertex up to reflection."""
    turn = defaultdict(dict)
    for v, w in faces:
        for i, x in enumerate(v):
            turn[x][v[i - 1]] = v[(i + 1) % len(v)], str(w[i])
    out = {}
    for x, row in turn.items():
        y = first = next(iter(row))
        s = ""
        for _ in row:
            y, a = row[y]
            s += a
        assert y == first
        out[x] = min(t[i:] + t[:i] for t in (s, s[::-1]) for i in range(len(s)))
    return out


def prescription(faces, apex):
    """Keep edges between two apices at two. Use the local rule elsewhere."""
    roles = defaultdict(dict)
    for i, (v, w) in enumerate(faces):
        for edge, a, b in zip(edges(v), w, w[1:] + w[:1]):
            role = 'unit'
            if w[0] == 4:
                role = 'rectangle'
            elif len(w) == 4 and w[0] != w[2]:
                role = {6: 'long', 9: 'leg', 12: 'short'}[a + b]
            roles[edge][i] = role
    lengths = {}
    for i, (v, w) in enumerate(faces):
        e = edges(v)
        neighbors = []
        for edge in e:
            j, = set(roles[edge]) - {i}
            neighbors.append(roles[edge][j])
        row = [1] * len(v)
        if w[0] == 4:
            row = [int(n not in ('rectangle', 'short')) for n in neighbors]
            assert row in ([0, 1, 0, 1], [1, 0, 1, 0])
        elif len(w) == 3:
            row = [1 + int(set(edge) <= apex) for edge in e]
            assert len(set(row)) == 1
        elif len(w) == 4 and w[0] != w[2]:
            k, = [j for j, edge in enumerate(e) if roles[edge][i] == 'long']
            s = (k + 2) % 4
            if set(e[k]) <= apex:
                row[k] = 2
            elif neighbors[s] in ('short', 'leg', 'rectangle'):
                row[s] = 0
            else:
                row[k - 1] = row[(k + 1) % 4] = 0
            assert row[k] == row[s] + row[k - 1] and row[k - 1] == row[(k + 1) % 4]
        for edge, a in zip(e, row):
            assert lengths.setdefault(edge, a) == a
            assert (a == 2) == (set(edge) <= apex)
    return lengths


def contract(faces, lengths):
    zeros = [e for e, h in lengths.items() if h == 0]
    assert len({v for e in zeros for v in e}) == 2 * len(zeros)
    merge = {b: a for a, b in zeros}
    out = []
    after = {}
    for e, h in lengths.items():
        if h:
            key = tuple(sorted(merge.get(i, i) for i in e))
            assert key[0] != key[1] and after.setdefault(key, h) == h
    for v, w in faces:
        z = [merge.get(i, i) for i in v]
        z = [x for j, x in enumerate(z) if x != z[j - 1]]
        if len(z) >= 3:
            assert len(z) == len(w) or (len(z) == 3 and len(w) == 4)
            out.append((z, w if len(z) == len(w) else [3, 3, 3]))
    assert {e for v, w in out for e in edges(v)} == set(after)
    u = {x for x, s in stars(out).items() if s == '33333'}
    assert all((h == 2) == (set(edge) <= u) for edge, h in after.items())
    return out


def augment(base, sites):
    """Pyramids at the chosen pentagons. No two sites may share an edge.

    Merge a triangle with the pyramid triangles on its marked edges. Two
    marked edges make their common vertex straight. Three make a large T.
    """
    new = {}
    for k, j in enumerate(sites):
        v, w = base[j]
        for a, b in zip(v, v[1:] + v[:1]):
            if (a, b) in new:
                return None
            new[b, a] = 100 + k
    out = []
    for j, (v, w) in enumerate(base):
        if j in sites:
            continue
        if len(v) == 5:
            out.append((v, w))
            for a, b in zip(v, v[1:] + v[:1]):
                if (a, b) in new:
                    out.append(([b, a, new[a, b]], [3] * 3))
        else:
            cycle = []
            for i, x in enumerate(v):
                y = v[(i + 1) % 3]
                n = ((v[i - 1], x) in new) + ((x, y) in new)
                if n < 2:
                    cycle.append((x, 3 + 3 * n))
                if (x, y) in new:
                    cycle.append((new[x, y], 3))
            vs, ws = zip(*cycle)
            out.append((list(vs), list(ws)))
    return out


def references(p):
    result = {}
    for name, base in [('dodecahedron', model(False, 1)),
                       ('J34', model(True, 1)), ('icosidodecahedron', model(True, 0))]:
        pentagons = [i for i, (v, w) in enumerate(base) if len(v) == 5]
        for sites in combinations(pentagons, 12 - p):
            q = augment(base, sites)
            if q is None:
                continue
            key = canonical(q)
            if key in result:
                assert result[key]['base'] == name
                continue
            result[key] = dict(base=name, sites=list(sites))
    return result


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with gzip.open(SOURCE) as f:
        models = json.load(f)['types']
    report = {}
    ordinary = {'555', '566', '3536', '3535', '3355', '33335'}
    for p in (10, 9, 8, 7):
        refs = references(p)
        groups = defaultdict(Counter)
        diagnostics = Counter()
        for t in models.values():
            if t['pentagons'] != p:
                continue
            fs = t['faces']
            has_r = any(4 in w for v, w in fs)
            diagnostics['saved'] += 1
            link = stars(fs)
            apex = {v for v, s in link.items() if s == '33333'}
            if has_r:
                diagnostics['rectangular'] += 1
                if p != 10:
                    continue
                assert sum(4 in w for v, w in fs) == 3
                assert Counter(link.values())['3346'] == 4
            else:
                diagnostics['without_rectangles'] += 1
                if set(link.values()) - ordinary - {'33333'}:
                    diagnostics['other_stars'] += 1
                    continue
                assert len(apex) == 12 - p
            lengths = prescription(fs, apex)
            pairs = [e for e, h in lengths.items() if h == 2]
            if p == 10:
                status, binary, _ = choices(fs)
                if pairs:
                    assert len(pairs) == 1 and status == 'conflict'
                    assert sum(pairs[0] in edges(v) and len(v) == 4 and w[0] != w[2]
                               for v, w in fs) == 2
                else:
                    assert status == 'forced_matching' and binary == lengths
            q = contract(fs, lengths)
            key = canonical(q)
            assert key in refs
            assert sum(1 for v, w in q if len(w) == 5) == p
            assert sum(1 for s in stars(q).values() if s == '33333') == 12 - p
            assert sum(1 for v, w in q if len(w) == 4 and w[0] != w[2]) == sum(
                1 for v, w in fs if len(w) == 4 and w[0] != w[2] and
                any(lengths[e] == 2 for e in edges(v)))
            groups[key][('R' if has_r else 'no R', len(pairs))] += 1
            diagnostics['compared'] += 1
        rows = []
        for key, count in groups.items():
            rows.append(dict(**refs[key], types=sum(count.values()),
                             rectangles=sum(n for (s, k), n in count.items() if s == 'R'),
                             doubled_edges=sorted({k for s, k in count}),
                             faces=key))
        report[p] = dict(**diagnostics, parents=len(groups), reference_maps=len(refs),
                         rows=sorted(rows, key=lambda row: -row['types']))
    print(json.dumps(report, separators=(',', ':')))


if __name__ == '__main__':
    main()
