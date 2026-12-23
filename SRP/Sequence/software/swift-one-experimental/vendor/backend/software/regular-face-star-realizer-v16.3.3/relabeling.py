"""One orbit-maximum rule for SRP face lists, with exact fixed-label recovery.

A permutation p sends the label at position i to the label at p[i]. Its
action used here is pullback: the new metric has D'[i,j] = D[p[i],p[j]].
For any chosen pair e and any metric, a group member sends e to a pair
maximizing D on its orbit. Keep equality. Consequently every admissible
orbit has a representative, and pulling a representative back by every p
restores the orbit. A complete squared-distance matrix determines a labeled
configuration up to Euclidean isometry including reflection.
"""
from itertools import combinations
from numbers import Rational
from pathlib import Path
import sys

LEGACY = Path(__file__).resolve().parents[1] / 'srp-realizations-v0.1'
sys.path.insert(0, str(LEGACY))
from algebraic import A
from symmetry import automorphisms


def _exact_compare(a, b):
    if not isinstance(a, (Rational, A)) or not isinstance(b, (Rational, A)):
        raise TypeError('Expected exact rationals or real qqbar numbers, or an exact comparator')
    if a is b or a == b:
        return 0
    if isinstance(a, Rational) and isinstance(b, Rational):
        return 1 if a > b else -1
    if isinstance(a, A) and isinstance(b, Rational) and b == 0:
        return a.sign()
    return ((a if isinstance(a, A) else A(a)) - b).sign()


def _pullback(matrix, permutation):
    return tuple(tuple(matrix[i][j] for j in permutation) for i in permutation)


class FaceAction:
    """Face labels may be integers or strings. Permutation indices refer to labels.

    A caller supplying another exact field can pass compare(a,b), which must
    decide -1, 0, or 1 algebraically. Uncertain comparisons must raise.
    """
    def __init__(self, faces, compare=None):
        cycles = [tuple(f) for f in faces]
        if not cycles or any(len(f) < 3 for f in cycles):
            raise ValueError('Expected nonempty cyclic faces of length at least three')
        if any(type(v) not in (int, str) for f in cycles for v in f):
            raise ValueError('Vertex labels must be integers or strings')
        if any(len(set(f)) != len(f) for f in cycles):
            raise ValueError('A face repeats a vertex')
        self.labels = tuple(sorted({v for f in cycles for v in f},
                                   key=lambda v: (isinstance(v, str), v)))
        self._indices = {v:i for i,v in enumerate(self.labels)}
        indexed = [[self._indices[v] for v in f] for f in cycles]
        boundaries = {frozenset(frozenset((a,b)) for a,b in zip(f,f[1:]+f[:1]))
                      for f in indexed}
        if len(boundaries) != len(indexed):
            raise ValueError('Repeated face cycle')
        self.permutations = tuple(automorphisms(indexed))
        self._pairs = tuple(combinations(range(len(self.labels)), 2))
        self.compare = _exact_compare if compare is None else compare

    def _pair_indices(self, pair):
        a, b = pair
        if a == b or a not in self._indices or b not in self._indices:
            raise ValueError('Expected two distinct labels from this face list')
        return self._indices[a], self._indices[b]

    def pair_orbit(self, pair, *, fixing=None):
        """Images of an unordered pair, optionally fixing another pair setwise."""
        i, j = self._pair_indices(pair)
        group = self.permutations
        if fixing is not None:
            a,b = self._pair_indices(fixing)
            group = (p for p in group if {p[a],p[b]}=={a,b})
        images = {tuple(sorted((p[i],p[j]))) for p in group}
        return tuple((self.labels[a],self.labels[b]) for a,b in sorted(images))

    def _matrix(self, matrix, compare):
        n = len(self.labels)
        rows = tuple(tuple(row) for row in matrix)
        if len(rows) != n or any(len(row) != n for row in rows):
            raise ValueError('Expected a full squared-distance matrix in face label order')
        for i in range(n):
            if compare(rows[i][i], 0) != 0:
                raise ValueError('Nonzero squared distance on diagonal')
        for i,j in self._pairs:
            if compare(rows[i][j], rows[j][i]) != 0 or compare(rows[i][j], 0) < 0:
                raise ValueError('Invalid squared-distance matrix')
        return rows

    def maximal(self, matrix, pair, compare=None):
        cmp = self.compare if compare is None else compare
        D = self._matrix(matrix, cmp)
        i, j = self._pair_indices(pair)
        return all(cmp(D[i][j], D[p[i]][p[j]]) >= 0 for p in self.permutations)

    def maximizer(self, matrix, pair, compare=None):
        """Give one maximizing permutation and its exact relabeled metric."""
        cmp = self.compare if compare is None else compare
        D = self._matrix(matrix, cmp)
        i,j = self._pair_indices(pair)
        best = self.permutations[0]
        for p in self.permutations[1:]:
            if cmp(D[p[i]][p[j]], D[best[i]][best[j]]) > 0:
                best = p
        return best, _pullback(D,best)

    def restore_partition(self, matrices, compare=None):
        """Return distinct (source index, permutation, metric) and a labeling table.

        The caller establishes existence, admissibility and coverage of the
        source poses. This operation only changes labels. It is independent
        of coordinates, choice of pair, charts, and sizes of stabilizers.
        The table entry [source][group index] is the corresponding output ID.
        """
        cmp = self.compare if compare is None else compare
        records, table = [], []
        for source,matrix in enumerate(matrices):
            D = self._matrix(matrix,cmp)
            row = []
            for p in self.permutations:
                image = _pullback(D,p)
                for output,(_,_,old) in enumerate(records):
                    if all(cmp(image[i][j],old[i][j]) == 0 for i,j in self._pairs):
                        break
                else:
                    output = len(records)
                    records.append((source,p,image))
                row.append(output)
            table.append(row)
        return records,table

    def restore_all(self, matrices, compare=None):
        """Yield distinct (source index, permutation, metric) across all inputs."""
        yield from self.restore_partition(matrices,compare)[0]

    def restore(self, matrix, compare=None):
        """Return (permutation, metric) records for a single source pose."""
        return [(p,D) for _,p,D in self.restore_all([matrix],compare)]
