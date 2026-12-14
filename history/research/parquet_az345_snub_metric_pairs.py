"""Count split assignments surviving necessary single- and two-site length tests.

This tests the 2^38 two-Z snub family. Every optional pair of triangles shares
the boundary-length relations of an A. Splitting it further requires equality
of two consecutive sides. All calculations concern the six-dimensional length
kernel of the relaxed system. Neither convex folding nor spatial support is
assumed for a positive length witness.
"""
from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from itertools import combinations

from parquet_az345_audit_snub import references, verify
from parquet_az345_snub_local_prune import quadrilateral
from parquet_small_z_3355_22_exact_lengths import PHI, rref, sign, verdict
from parquet_small_z_3355_cap_budget_ab8_metric import metric_forms


def relaxed_family():
    faces = next(fs for _, name, fs, _ in references() if name == 'Snub Dodecahedron (laevo)')
    with redirect_stdout(StringIO()):
        matching, (first, second, switch, stabilizer) = verify()
    assert stabilizer == 1
    base = [(tuple(v), (5,)*5) for v in faces if len(v) == 5]
    optional = []
    for pair in matching:
        marked = pair in (first, second)
        edges, angles = quadrilateral(faces, pair, set(switch) if marked else set())
        corners = [set(edges[i-1]) & set(e) for i, e in enumerate(edges)]
        assert all(len(s) == 1 for s in corners)
        vertices = tuple(next(iter(s)) for s in corners)
        word = tuple(3 if a == 60 else 6 for a in angles)
        base.append((vertices, word))
        if not marked:
            optional.append((pair, edges[0], edges[1]))
    forms, independent = metric_forms(base)
    assert len(independent) == 6
    splits = [tuple(x-y for x,y in zip(forms[a],forms[b])) for _, a,b in optional]
    return [pair for pair,_,_ in optional], list(dict.fromkeys(forms.values())), splits


def positive_after_splits(lengths, equations):
    dimension = len(lengths[0])
    mat, pivots = rref([list(row) for row in equations], dimension)
    free = sorted(set(range(dimension)) - set(pivots))
    basis = mat.to_list()[:len(pivots)]
    reduced = [tuple(r[i]-sum((r[j]*p[i] for j,p in zip(pivots,basis)),PHI.zero)
                     for i in free) for r in lengths]
    if any(all(sign(c) <= 0 for c in row) for row in reduced):
        # The independent parameters are actual edge lengths, hence positive.
        return False
    if all(sign(sum(row,PHI.zero)) > 0 for row in reduced):
        return True
    status, _ = verdict(tuple(dict.fromkeys(reduced)))
    # The LP only proposes candidates. The helper checks positivity of the
    # primal witness or of a nonzero dual dependence over Q(sqrt(5)).
    assert status in ('positive','impossible'), status
    return status == 'positive'


def audit():
    names, lengths, splits = relaxed_family()
    good = {i for i,row in enumerate(splits) if positive_after_splits(lengths,[row])}
    conflicts = [(i,j) for i,j in combinations(sorted(good),2)
                 if not positive_after_splits(lengths,[splits[i],splits[j]])]
    neighbors = [0]*len(names)
    for a,b in conflicts:
        neighbors[a] |= 1 << b
        neighbors[b] |= 1 << a

    @cache
    def independent_sets(mask):
        if not mask:
            return 1
        v = max((i for i in good if mask & (1 << i)),
                key=lambda i: (mask & neighbors[i]).bit_count())
        if not mask & neighbors[v]:
            return 1 << mask.bit_count()
        without = mask ^ (1 << v)
        return independent_sets(without) + independent_sets(without & ~neighbors[v])

    upper = independent_sets(sum(1 << i for i in good))
    assert (len(names)-len(good),len(conflicts),upper) == (4,33,86814720)
    return ([names[i] for i in range(len(names)) if i not in good],
            [(names[i],names[j]) for i,j in conflicts], upper)


if __name__ == '__main__':
    singles, pairs, upper = audit()
    print('Infeasible individual splits', singles)
    print('Further pairwise conflicts', pairs)
    print('Assignments left after tests of one and two sites', upper)
