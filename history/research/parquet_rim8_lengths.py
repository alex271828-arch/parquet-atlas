"""Exact intrinsic shared-length witnesses on the 484 octagonal rim patterns.

Each side of a forced bridge is shared by its adjacent panels. A side used
twice in specifying a bridge is a single length, even if the two proposed
panels on its far side cannot be the same face of a polyhedron.
"""

import argparse
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from flint import fmpq_mat
from scipy.optimize import linprog

from parquet_sixty_acute_rims import CATALOGUE
from parquet_sixty_six_belts import reverse_arc


class Partition:
    def __init__(self, n):
        self.p = list(range(n))

    def root(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def join(self, a, b):
        a, b = self.root(a), self.root(b)
        if a == b:
            return False
        self.p[max(a, b)] = min(a, b)
        return True


def intervals(arcs):
    states = sum(arcs, ())
    width = len(arcs[0])
    assert len(arcs) == 3 and all(len(a) == width for a in arcs)
    for j, state in enumerate(states):
        i, r = 2 * (j // width), j % width
        next_i = (i + 2) % 6
        if r < width-1:
            cores = [(i, width-1-r)]
            labels = ()
        elif i == 4:
            cores = [(i, 0), (0, width)]
            labels = (3,)
        else:
            cores = [(i, 0), (i + 1, 0), (next_i, width)]
            labels = (6, 6)
        yield cores, (state[-1], *labels, states[(j + 1) % len(states)][0])


def preferred_word(segment, panel_size=8):
    # Use triangle cut at the prescribed corners; a second adjacent pair
    # of 120-degree corners represents a second clipped triangle vertex.
    if segment[0] in (4, panel_size):
        return (segment[0],) * segment[0]
    k = (
        segment.count(6)
        if len(segment) == 2
        else (int(segment[0] == 6) + int(segment[-1] == 6) + int(len(segment) == 4))
    )
    word_len = 3 + k
    return next(
        w
        for w in CATALOGUE.corner_words(segment[0])
        if w[: len(segment)] == segment
        and len(w) == word_len
        and (k != 1 or (3, 3) in zip(w, w[1:] + w[:1]))
    )


def patch(arcs, interval_words=None, *, panel_size=8, corner_words=None):
    """Construct the disk with the specified oriented words on the rim intervals."""
    states = sum(arcs, ())
    if interval_words is not None and len(interval_words) != len(states):
        raise ValueError("Supply one face word per rim interval")
    faces, glues, rims = [], [], {}

    def add(word):
        first = sum(map(len, faces))
        faces.append(word)
        return list(range(first, first + len(word)))

    seed = add((3, 6, 6, 6, 6))
    # Reverse the marked face traversal. Its outgoing side at corner 0 is
    # base 4. All the other core faces traverse base i from corner i to i+1.
    assert all(len(arc) == panel_size-4 for arc in arcs)
    panels = [add((n,) * n) for n in (panel_size, 4, panel_size, 4, panel_size)]
    for i, p in enumerate(panels):
        glues.extend(((seed[4 - i], p[0]), (p[-1], panels[i - 1][1])))
        for j, h in enumerate(p[2:-1]):
            rims[i, j] = h
    coming, going = {}, {}
    for j, (cores, segment) in enumerate(intervals(arcs)):
        word = preferred_word(segment,panel_size) if interval_words is None else interval_words[j]
        assert word in CATALOGUE.corner_words(segment[0])
        assert word[: len(segment)] == segment
        f = add(word)
        glues.extend((rims[key], h) for key, h in zip(cores, f))
        going[j] = f[-1]
        coming[(j + 1) % len(states)] = f[len(cores)]
    for j, state in enumerate(states):
        if len(state) == 2:
            glues.append((coming[j], going[j]))
        else:
            word = (state[1],) * state[1] if corner_words is None else corner_words[j]
            assert word[0] == state[1] and word in CATALOGUE.corner_words(state[1])
            f = add(word)
            glues.extend(((coming[j], f[-1]), (going[j], f[0])))
    return faces, glues


def connected(graph):
    frontier = [next(iter(graph))]
    reached = set(frontier)
    while frontier:
        v = frontier.pop()
        for neighbor in graph[v] - reached:
            reached.add(neighbor)
            frontier.append(neighbor)
    return len(reached) == len(graph)


def disk_topology(rings):
    """Verify a face-to-face disk with a simple boundary and manifold links."""
    vertices_per_face = []
    links = defaultdict(lambda: defaultdict(set))
    edge_counts = Counter()
    for ring in rings:
        if len(set(ring)) != len(ring):
            return None
        face_edges = {frozenset((a, b)) for a, b in zip(ring, ring[1:] + ring[:1])}
        for other, other_edges in vertices_per_face:
            common = frozenset(ring) & other
            if len(common) >= 2 and (common not in face_edges or common not in other_edges):
                return None
        vertices_per_face.append((frozenset(ring), face_edges))
        edge_counts.update(face_edges)
        for i, v in enumerate(ring):
            a, b = ring[i - 1], ring[(i + 1) % len(ring)]
            if b in links[v][a]:
                return None
            links[v][a].add(b)
            links[v][b].add(a)
    boundary = defaultdict(set)
    graph = defaultdict(set)
    for (a, b), count in edge_counts.items():
        graph[a].add(b)
        graph[b].add(a)
        if count == 1:
            boundary[a].add(b)
            boundary[b].add(a)
        elif count != 2:
            return None
    if not connected(graph) or not boundary or not connected(boundary):
        return None
    if any(len(neighbors) != 2 for neighbors in boundary.values()):
        return None
    for v, link in links.items():
        ends = {w for w, neighbors in link.items() if len(neighbors) == 1}
        if (
            not connected(link)
            or any(len(neighbors) > 2 for neighbors in link.values())
            or ends != boundary.get(v, set())
        ):
            return None
    if len(links) - len(edge_counts) + len(rings) != 1:
        return None
    return True


def identify(faces, glues, enforce=False):
    glues = list(glues)
    labels = sum((list(w) for w in faces), [])
    n = len(labels)
    next_side, start, size = [], [], []
    for face in faces:
        s, k = len(next_side), len(face)
        next_side += [s + (i + 1) % k for i in range(k)]
        start += [s] * k
        size += [k] * k
    sides = Partition(n)
    if enforce:
        # Multiple prescribed neighbors across a single oriented side must be
        # cyclically identical copies of a single face. Propagate this equality.
        while True:
            opposed = defaultdict(set)
            for a, b in glues:
                a, b = sides.root(a), sides.root(b)
                opposed[a].add(b)
                opposed[b].add(a)
            changed = False
            for opposite in opposed.values():
                a, *others = sorted(opposite)
                for b in others:
                    if size[a] != size[b]:
                        return None
                    x, y = a, b
                    for _ in range(size[a]):
                        if labels[x] != labels[y]:
                            return None
                        changed |= sides.join(x, y)
                        x, y = next_side[x], next_side[y]
            if changed:
                continue
            vertices = Partition(n)
            for h in range(n):
                vertices.join(h, sides.root(h))
            for a, b in glues:
                vertices.join(a, next_side[b])
                vertices.join(b, next_side[a])
            shared = defaultdict(list)
            for h in range(n):
                if sides.root(h) != h:
                    continue
                a, b = vertices.root(h), vertices.root(next_side[h])
                if a == b:
                    return None
                shared[tuple(sorted((a, b)))].append((a, b, h))
            for items in shared.values():
                if len(items) == 1:
                    continue
                if len(items) > 2:
                    return None
                (a, b, h), (c, d, k) = items
                if a != d or b != c:
                    return None
                if k not in opposed[h]:
                    glues.append((h, k))
                    changed = True
            if changed:
                continue
            rings = []
            for f in sorted(set(start)):
                if min(start[sides.root(h)] for h in range(f, f + size[f])) == f:
                    rings.append([vertices.root(h) for h in range(f, f + size[f])])
            if not disk_topology(rings):
                return None
            break
        if any(sides.root(a) == sides.root(b) for a, b in glues):
            return None
        for i in range(n):
            if i != sides.root(i) and start[i] == start[sides.root(i)]:
                return None
    edges = Partition(n)
    for i in range(n):
        edges.join(i, sides.root(i))
    for a, b in glues:
        edges.join(a, b)
    names = sorted({edges.root(i) for i in range(n)})
    to_col = {e: i for i, e in enumerate(names)}
    result = []
    s = 0
    for w in faces:
        result.append([(to_col[edges.root(s + j)], v) for j, v in enumerate(w)])
        s += len(w)
    return result, len(names)


@cache
def directions(word):
    """(x0,x1,y0,y1), scaled so that coordinates are in Z[sqrt(2)]."""
    if all(k in (3, 6) for k in word):
        # Use the oblique triangular-lattice basis.
        steps = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
        d = 0
        result = []
        for i in range(len(word)):
            x, y = steps[d]
            result.append((x, 0, y, 0))
            d = (d + 6 // word[(i + 1) % len(word)]) % 6
    else:
        steps = (
            (2, 0, 0, 0),
            (0, 1, 0, 1),
            (0, 0, 2, 0),
            (0, -1, 0, 1),
            (-2, 0, 0, 0),
            (0, -1, 0, -1),
            (0, 0, -2, 0),
            (0, 1, 0, -1),
        )
        d = 0
        result = []
        for i in range(len(word)):
            result.append(steps[d])
            d = (d + 8 // word[(i + 1) % len(word)]) % 8
    assert d == 0
    return result


def exact_lengths(model):
    faces, n = model
    mat = np.zeros((2 * len(faces), n, 2), dtype=int)
    for i, f in enumerate(faces):
        for (j, _), (x, u, y, v) in zip(f, directions(tuple(k for _, k in f))):
            mat[2 * i, j] += (x, u)
            mat[2 * i + 1, j] += (y, v)
    a, b = mat[:, :, 0], mat[:, :, 1]
    num = linprog(
        np.ones(n),
        A_eq=a + sqrt(2) * b,
        b_eq=np.zeros(a.shape[0]),
        bounds=(1, None),
        method="highs",
    )
    if not num.success:
        return None
    # The conjugate solution may be chosen identically zero. Round the free
    # coefficients of (x/2, x/(2sqrt(2))) and solve the pivot coordinates
    # exactly. Verify positivity and both rational components of every closure.
    system = np.block([[a, 2 * b], [b, a]])
    m = fmpq_mat(system.tolist())
    reduced, rank = m.rref()
    goal = np.concatenate((num.x / 2, num.x / (2 * sqrt(2))))
    values = [int(round(x * 10**7)) for x in goal]
    for row in range(rank):
        col = next(j for j in range(2 * n) if reduced[row, j])
        values[col] = -sum(
            reduced[row, j] * values[j] for j in range(col + 1, 2 * n) if reduced[row, j]
        )
    vec = fmpq_mat(2 * n, 1, values)
    assert m * vec == fmpq_mat(m.nrows(), 1)
    for r, s in zip(values[:n], values[n:]):
        assert (
            r >= 0
            and s >= 0
            and (r > 0 or s > 0)
            or r > 0
            and s < 0
            and r * r > 2 * s * s
            or r < 0
            and s > 0
            and r * r < 2 * s * s
        )
    return list(zip(values[:n], values[n:]))


def patterns(arcs=None):
    if arcs is None:
        path = Path(__file__).resolve().parents[1] / "output/parquet-sixty-six-belts.json"
        (n8,) = (r for r in json.loads(path.read_text())["closures_by_panel_size"] if r["n"] == 8)
        arcs = [tuple(map(tuple, p)) for p in n8["oriented_free_arc_words"]]
    for triple in product(arcs, repeat=3):
        if triple > tuple(reverse_arc(p) for p in reversed(triple)):
            continue
        if any(len(s) == 3 for p in triple for s in p):
            yield tuple(arcs.index(p) + 1 for p in triple), triple


def incompatible_bridge(arcs):
    # A bridge starting and ending in 60-degree sectors is forced to be T
    # (acute seed spoke) or Z (rectangular spoke). Its sole remaining side
    # has just one opposite facet. The two labels there force octagons or
    # rectangles, so a 4/8 mismatch is impossible for every word choice.
    for i, path in enumerate(arcs):
        left, right = path[-1], arcs[(i + 1) % 3][0]
        if left[-1] == right[0] == 3 and left[-2] != right[1]:
            assert {left[-2], right[1]} == {4, 8}
            return True
    return False


def census(arcs=None):
    formal, face_to_face, conflict = [], [], []
    for key, triple in patterns(arcs):
        faces, glues = patch(triple)
        assert exact_lengths(identify(faces, glues))
        formal.append(key)
        proper = identify(faces, glues, enforce=True)
        if incompatible_bridge(triple):
            assert proper is None
            conflict.append(key)
        else:
            assert proper is not None and exact_lengths(proper)
            face_to_face.append(key)
    assert len(formal) == 484
    return {
        "counts": {
            "formal_shared_length_witnesses": len(formal),
            "forced_face_conflicts": len(conflict),
            "face_to_face_shared_length_witnesses": len(face_to_face),
        },
        "pattern_indices": "one-based triples of oriented_free_arc_words in parquet-sixty-six-belts.json",
        "metric_certificate": "strictly positive Q(sqrt(2)) edge lengths; exact vector closure on every incident facet",
        "topology": "each positive face-to-face witness is a connected disk with one simple boundary, connected vertex links, and Euler characteristic 1",
        "face_to_face_shared_length_witnesses": face_to_face,
        "forced_face_conflicts": conflict,
    }


def certificate(indices):
    """Export one metric using the edge numbering in the face list."""
    matches = [p for key, p in patterns() if key == tuple(indices)]
    if not matches:
        raise ValueError("Expected the one-based indices of a canonical quadrivalent rim.")
    faces, glues = patch(matches[0])
    proper = identify(faces, glues, enforce=True)
    if proper is None:
        return {"indices": indices, "forced_face_conflict": True}
    coefficients = exact_lengths(proper)
    return {
        "indices": indices,
        "edge_lengths_a_plus_b_sqrt2": [[str(a), str(b)] for a, b in coefficients],
        "face_sides_with_angles": proper[0],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pattern",
        type=int,
        nargs=3,
        metavar=("A", "M", "C"),
        help="export an individual exact metric in the edge numbering of its faces",
    )
    args = parser.parse_args()
    print(json.dumps(certificate(args.pattern) if args.pattern else census(), indent=2))
