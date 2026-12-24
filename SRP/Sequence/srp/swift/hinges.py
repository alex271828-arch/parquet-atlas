"""Validate an oriented sphere and minimize the number of hinge seeds.

The label order used by every solver is the order in the input Map. A hinge
becomes known when either endpoint has at most three unknown incident hinges.
The minimum k refers to this propagation rule, independently of geometric
realizability or the dimension of a solution set.
"""

from collections import defaultdict
from functools import cached_property, lru_cache
from itertools import combinations
from math import lcm

from srp.maps import Map


class Unresolved(Exception):
    """An inconclusive geometric check cannot close a branch."""


class Surface:
    """One oriented map for the marking, the search and the embedding tests."""

    def __init__(self, source: Map):
        self.source = source
        self.n = len(source.labels)
        self.faces = _orient(source.dense())
        self.edges = set()
        self.corners = [{} for _ in range(self.n)]
        around = [{} for _ in range(self.n)]
        for f in self.faces:
            for i, v in enumerate(f):
                a, b = f[i - 1], f[(i + 1) % len(f)]
                self.edges.add((a, v) if a < v else (v, a))
                # Positive link order is a -> b. Both fold constructions
                # traverse it backwards, carrying the size of the sector.
                around[v][a] = b
                self.corners[v][b] = a, len(f)
        self.links = []
        for v, link in enumerate(around):
            cycle = [next(iter(link))]
            for _ in range(len(link) - 1):
                cycle.append(link[cycle[-1]])
            if len(link) < 3 or len(set(cycle)) != len(link) or link[cycle[-1]] != cycle[0]:
                raise ValueError(f"Invalid link at vertex {v}")
            self.links.append(cycle)
        if self.n - len(self.edges) + len(self.faces) != 2:
            raise ValueError("Expected a spherical map")

    def marking(self):
        """Require positive defect and return seeds and peeling order in input labels."""
        self._check_faces()
        seeds, order = _minimum([frozenset(link) for link in self.links])
        labels = self.source.labels
        return dict(
            k=len(seeds),
            seeds=[[labels[v], labels[w]] for v, w in seeds],
            order=[labels[v] for v in order],
        )

    def _check_faces(self):
        # Use integer angle units pi / unit. Distinct prescribed faces may
        # meet along an edge or at one vertex, never along a face diagonal.
        unit = lcm(*map(len, self.faces))
        angles = [0] * self.n
        diagonals = set()
        for face in self.faces:
            m = len(face)
            angle = unit - 2 * (unit // m)
            for v in face:
                angles[v] += angle
            for a, b in combinations(range(m), 2):
                if b - a in (1, m - 1):
                    continue
                pair = tuple(sorted((face[a], face[b])))
                if pair in diagonals:
                    raise ValueError("Two faces share a diagonal")
                diagonals.add(pair)
        if not diagonals.isdisjoint(self.edges):
            raise ValueError("An edge coincides with a face diagonal")
        if any(a >= 2 * unit for a in angles):
            raise ValueError("Expected strictly positive angle defects")

    @cached_property
    def directed(self):
        """Each directed edge locates the face and corner from which it departs."""
        return {
            (v, f[(j + 1) % len(f)]): (i, j)
            for i, f in enumerate(self.faces)
            for j, v in enumerate(f)
        }

    @property
    def base(self):
        """Pin the first largest face in either fold construction."""
        return max(range(len(self.faces)), key=lambda i: len(self.faces[i]))

    @cached_property
    def automorphisms(self):
        """Compute the signed vertex permutations at most once for this map."""
        actions = tuple(_automorphisms(self.faces, self.n))
        if not actions:
            raise Unresolved("Identity permutation missing")
        return actions


def _orient(faces):
    """Orient the dual graph from the first face, preserving its orientation."""
    edges = defaultdict(list)
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            edges[min(a, b), max(a, b)].append((i, a < b))

    neighbors = defaultdict(list)
    for incident in edges.values():
        if len(incident) != 2:
            raise ValueError("Each edge must belong to exactly two faces")
        (i, a), (j, b) = incident
        neighbors[i].append((j, a == b))
        neighbors[j].append((i, a == b))
    flip, stack = {0: False}, [0]
    while stack:
        i = stack.pop()
        for j, opposite in neighbors[i]:
            required = flip[i] ^ opposite
            if j not in flip:
                flip[j] = required
                stack.append(j)
            elif flip[j] != required:
                raise ValueError("Inconsistent face orientations")
    if len(flip) != len(faces):
        raise ValueError("Disconnected face map")
    return [face[::-1] if flip[i] else face for i, face in enumerate(faces)]


def _peel(adj, active):
    """Remove every free vertex, leaving the unique residual 4-core."""
    live = set(active)
    order = [v for v in sorted(live) if len(adj[v] & live) <= 3]
    for v in order:
        live.remove(v)
        for w in sorted(adj[v] & live):
            if len(adj[w] & live) == 3:
                order.append(w)
    return frozenset(live), order


def _minimum(adj):
    """Search by the first paid vertex, without enumerating edge subsets.

    Free steps may always be performed first. In a nonempty core, any
    successful marking must pay at least d(v)-3 seeds at its first vertex v.
    Conversely any d(v)-3 of those edges suffice to remove v. This leaves
    exactly the induced graph without v, independent of which edges were
    paid. Applying the same argument recursively proves minimality.
    """
    core, prefix = _peel(adj, range(len(adj)))
    if not core:
        return [], prefix

    @lru_cache(None)
    def search(live, budget):
        for v in sorted(live):
            neighbors = adj[v] & live
            cost = len(neighbors) - 3
            if cost > budget:
                continue
            rest, free = _peel(adj, live - {v})
            if rest:
                if cost == budget:
                    continue
                suffix = search(rest, budget - cost)
                if suffix is None:
                    continue
                seeds, order = suffix
            else:
                seeds, order = [], []
            paid = [tuple(sorted((v, w))) for w in sorted(neighbors)[:cost]]
            return paid + seeds, [v] + free + order
        return None

    # In a 5-regular core two seeds can open at most one star. Removing
    # that star still leaves every other vertex with at least four hinges.
    lower = 3 if all(len(adj[v] & core) == 5 for v in core) else 1
    # Each residual vertex has degree at most five by positive defect.
    for k in range(lower, 2 * len(core) + 1):
        answer = search(core, k)
        if answer is not None:
            seeds, order = answer
            return seeds, prefix + order
    raise ArithmeticError("Failed to produce a hinge marking")


def _automorphisms(faces, n):
    """Extend a directed edge, with either choice of side, across the sphere."""

    def darts(reverse):
        result = {}
        for f in faces:
            if reverse:
                f = f[::-1]
            for i, a in enumerate(f):
                b = f[(i + 1) % len(f)]
                result[a, b] = (b, f[(i + 2) % len(f)])
        return result

    source = darts(False)
    start = next(iter(source))
    for sign, target in [(1, source), (-1, darts(True))]:
        for image in target:
            perm, inverse, reached = {}, {}, {}
            stack = [(start, image)]
            while stack:
                u, v = stack.pop()
                if u in reached:
                    if reached[u] != v:
                        break
                    continue
                reached[u] = v
                i, j = u[0], v[0]
                if perm.setdefault(i, j) != j or inverse.setdefault(j, i) != i:
                    break
                stack.extend([(u[::-1], v[::-1]), (source[u], target[v])])
            else:
                if len(reached) != len(source) or len(perm) != n:
                    raise Unresolved("Disconnected map in symmetry check")
                yield sign, tuple(perm[i] for i in range(n))
