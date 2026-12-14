"""Find the pass-5 catalogue members admitting a three-dimensional Z-free normal coarsening.

A target on the original alphabet without Z can be given unit edges. Pulling
its unit model back to the old fan gives edge lengths zero or one. Conversely
these lengths integrate to a convex support function on the old fan. A planar
limit has at most two two-dimensional exposed faces, in the opposite directions
normal to its plane. Three positive-area old facets therefore certify dimension
three.
"""
from collections import Counter
import gzip
import json

from parquet_c5_witnesses import OUT, code
from parquet_z_3344_paired_anchors import save


def keys(a, b):
    return min(a, b), max(a, b)


class Classes:
    """Disjoint sets with smallest element as representative."""
    def __init__(self):
        self.parent = {}

    def find(self, x):
        parent = self.parent.setdefault(x, x)
        if x != parent:
            self.parent[x] = self.find(parent)
        return self.parent[x]

    def join(self, x, y):
        a, b = sorted((self.find(x), self.find(y)))
        self.parent[b] = a


class Problem:
    def __init__(self, faces):
        self.faces = faces
        equal = Classes()
        equations = []
        areas = []
        pentagons = []
        for ring, word in faces:
            edges = [keys(a, b) for a, b in zip(ring, ring[1:] + ring[:1])]
            for edge in edges:
                equal.find(edge)
            if len(set(word)) == 1 and len(word) in (3, 5):
                for edge in edges[1:]:
                    equal.join(edges[0], edge)
                areas.append((edges[0],))
                if len(word) == 5:
                    pentagons.append(edges[0])
            elif word[0] == word[2] and word[1] == word[3]:
                equal.join(edges[0], edges[2])
                equal.join(edges[1], edges[3])
                areas.append(tuple(edges[:2]))
            else:
                j, = [i for i in range(4) if word[i] == word[(i + 1) % 4] == 3]
                long, leg, short, other_leg = edges[j:] + edges[:j]
                equal.join(leg, other_leg)
                equations.append((long, leg, short))
                areas.append((leg,))

        representatives = sorted({equal.find(e) for e in equal.parent})
        masks = {r: 1 << i for i, r in enumerate(representatives)}
        self.bits = {e: masks[equal.find(e)] for e in equal.parent}
        self.full = (1 << len(representatives)) - 1
        self.areas = [sum({self.bits[e] for e in face}) for face in areas]
        self.pentagons = {self.bits[e] for e in pentagons}

        # All masks have at most three distinct variables. Equalities obtained
        # from other faces can identify two or even three of those variables.
        rows = {tuple(self.bits[e] for e in row) for row in equations}
        self.constraints = []
        for long, leg, short in sorted(rows):
            mask = long | leg | short
            candidates = {0, long | leg, long | short}
            valid = [x for x in candidates
                     if bool(x & long) == int(bool(x & leg)) + int(bool(x & short))]
            self.constraints.append((mask, valid))
        counts = Counter(v for row in rows for v in row)
        self.order = sorted(masks.values(), key=lambda v: (v not in self.pentagons, -counts[v], v))

    def solve(self, require_pentagon):
        def search(one, zero):
            while True:
                before = one | zero
                for mask, valid in self.constraints:
                    options = [x for x in valid if not x & zero and not (one & mask) & ~x]
                    if not options:
                        return None
                    common, union = mask, 0
                    for x in options:
                        common &= x
                        union |= x
                    one |= common
                    zero |= mask ^ union
                if (one | zero) == before:
                    break

            if require_pentagon and all(p & zero for p in self.pentagons):
                return None
            if sum(not (area & zero) for area in self.areas) < 3:
                return None
            if (one | zero) == self.full:
                return one
            bit = next(v for v in self.order if not (one | zero) & v)
            result = search(one | bit, zero)
            if result is not None:
                return result
            return search(one, zero | bit)
        return search(0, 0)

    def reduced(self, positive):
        vertices = Classes()
        for edge, bit in self.bits.items():
            if not positive & bit:
                vertices.join(*edge)
        parent = []
        for (ring, word), area in zip(self.faces, self.areas):
            if area & ~positive:
                continue
            cycle = tuple(dict.fromkeys(vertices.find(v) for v in ring))
            if len(cycle) != len(ring):
                assert len(cycle) == 3 and len(ring) == 4 and set(word) == {3, 6}
                word = (3, 3, 3)
            parent.append((cycle, tuple(word)))
        assert len(parent) >= 4
        assert all(len(set(w)) == 1 or w[0] == w[2] for _, w in parent)
        return parent


def has_z(model):
    return any(set(w) == {3, 6} and w[0] != w[2] for _, w in model['faces'])


def run():
    with gzip.open(OUT / 'parquet-pass-5-maps.jsonl.gz', 'rt') as src:
        models = list(map(json.loads, src))
    known = {d['id'] for d in models if not has_z(d)}
    results = {}
    parents = {}
    for model in models:
        identifier = model['id']
        if identifier in known:
            continue
        problem = Problem(model['faces'])
        mask = problem.solve(require_pentagon=True)
        if mask is None:
            mask = problem.solve(require_pentagon=False)
        if mask is None:
            results[identifier] = dict(status='no full-dimensional Z-free parent')
            continue
        facets = problem.reduced(mask)
        parent_id = code(facets)
        has_pentagon = any(len(w) == 5 for _, w in facets)
        assert not has_pentagon or parent_id in known
        status = 'pentagonal parent' if has_pentagon else 'parent without a pentagon'
        results[identifier] = dict(status=status, parent=parent_id, positive_edges=[
            e for e, v in sorted(problem.bits.items()) if mask & v])
        parents.setdefault(parent_id, facets)

    counts = Counter(v['status'] for v in results.values())
    save(OUT / 'parquet-c5-z-binary-parents.json.gz',
         dict(counts=counts, models=results, parents=parents))
    print(dict(counts), len(parents))


if __name__ == '__main__':
    run()
