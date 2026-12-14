"""Catalogue diagnostics for strict pass Z with rectangles. No completeness claim.

The targets are read from the archive. Parent matching uses the independent
four-source generator before either the Z test or positive length selection.
Run this file from the project root with python3.10.
"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "openings"))
from compare import ARCHIVE, audit
from canon import key
from direct import direct_length_test
from enumerate_z import MODELS, choices, checked, domains, Orbits
from grow import compatible_maps, describe, expand


def edge(x, y):
    return min(x, y), max(x, y)


def edges(v):
    return [edge(x, y) for x, y in zip(v, v[1:] + v[:1])]


def strips(faces):
    """In each rectangle join opposite sides. Follow each path or cycle."""
    next_edge = defaultdict(list)
    for i, (vs, w) in enumerate(faces):
        if w[0] == 4:
            sides = edges(vs)
            for j, e in enumerate(sides):
                next_edge[e].append((sides[j - 2], i))
    visited = set()
    for start in next_edge:
        if start in visited:
            continue
        sides, rectangles, stack = set(), set(), [start]
        while stack:
            e = stack.pop()
            if e in visited:
                continue
            visited.add(e)
            sides.add(e)
            for other, i in next_edge[e]:
                stack.append(other)
                rectangles.add(i)
        ends = {e for e in sides if len(next_edge[e]) == 1}
        yield sides, rectangles, ends


def contract(faces, sides, rectangles, ends):
    short = {edge(vs[j-1], x) for vs, w in faces
             for j, x in enumerate(vs) if w[j-1] == w[j] == 6}
    if len(ends) != 2 or not ends <= short:
        return None
    if len({x for e in sides for x in e}) != 2 * len(sides):
        return None
    merge = {y: x for x, y in sides}
    result = []
    for i, (vs, w) in enumerate(faces):
        if i in rectangles:
            continue
        new = [merge.get(x, x) for x in vs]
        if len(new) != len(set(new)):
            if len(set(new)) != 3 or not ends.intersection(edges(vs)):
                return None
            new, w = list(dict.fromkeys(new)), [3, 3, 3]
        result.append((new, w))
    return result


def angular_maps(job):
    name, sites = job
    result, error = checked(name, sites)
    if not result:
        return name, set()
    fs, xyz = result
    group = Orbits(fs)
    codes = set()
    for assignment in compatible_maps(fs, domains(fs, xyz)):
        cuts, insertions = describe(assignment)
        if any(kind == "R" for _, _, kind in insertions):
            continue
        if group.first(cuts, insertions):
            codes.add(key(expand(fs, assignment, insertions)))
    return name, codes


def labels(faces):
    result = defaultdict(list)
    for vs, w in faces:
        for x, a in zip(vs, w):
            result[x].append(a)
    return result


def remainder(faces):
    weight = {3: 2, 4: 3, 5: 4, 6: 4}
    return sum(12 - sum(weight[j] for j in w)
               for w in labels(faces).values() if 4 not in w and w != [3] * 5)

def main():
    with gzip.open(ARCHIVE, 'rt') as stream:
        records = json.load(stream)["types"]
    distribution, outside, lengths = Counter(), Counter(), Counter()
    parents = defaultdict(list)
    closed = 0
    for ident, obj in records.items():
        f = obj["faces"]
        p, u, has_r = audit(f)
        delta = 12 - p - u
        if not has_r or not delta:
            continue
        distribution[delta] += 1
        outside[remainder(f)] += 1
        paths = list(strips(f))
        closed += any(not ends for sides, rects, ends in paths)
        if delta != 2:
            continue
        candidates = []
        for sides, rects, ends in paths:
            g = contract(f, sides, rects, ends)
            if g is not None:
                candidates.append((g, len(rects)))
        assert len(candidates) == 1
        g, n = candidates[0]
        assert all(w[0] != 4 for _, w in g)
        assert sum(len(v) == 5 for v, w in g) == p
        assert sum(w == [3] * 5 for w in labels(g).values()) == u + 2
        has_z = any(len(w) == 4 and w[0] != w[2] for v, w in g)
        feasible = direct_length_test(g, {e for v, w in g for e in edges(v)})
        lengths[n, has_z, feasible] += 1
        parents[key(g)].append((ident, p, has_z, feasible))

    relevant = {p for group in parents.values() for _, p, _, _ in group}
    jobs = [(name, sites) for name in MODELS for sites in choices(name)
            if 12 - len(sites) in relevant]
    sources = defaultdict(set)
    with ProcessPoolExecutor(4) as pool:
        for name, codes in pool.map(angular_maps, jobs):
            for code in parents.keys() & codes:
                sources[code].add(name)
    rows = Counter((tuple(sorted(sources[k])), v[0][2], v[0][3]) for k, v in parents.items())
    print("Strict with rectangles", distribution.total(), "with closed strip", closed)
    print("By 12-p-u", sorted(distribution.items()))
    print("Unused half-units after apices and rectangle vertices", sorted(outside.items()))
    print("Delta 2 by (strip length, parent has Z, positive lengths)", lengths)
    print("Distinct parents", len(parents), "unmatched", sum(not sources[k] for k in parents))
    print("By (source, has Z, positive lengths)", rows)


if __name__ == "__main__":
    main()
