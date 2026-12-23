"""Project a short cycle of distance constraints onto its first chord.

A zero resultant supplies no restriction. Limits only bound the search
for equations. Failure to find one proves nothing.
"""

from flint import fmpz_poly
from cycles import relations, variables


def reduce_chain(p, eqs, chain, root):
    for i, k in chain:
        if p.degrees()[i] == 0:
            continue
        if p.total_degree() > 18 or len(p) > 220 or p.degrees()[i] > 10:
            return None
        p = p.resultant(eqs[k][1], i)
        if not p or len(p) > 480:
            return None
        if p.total_degree() > 4 and variables(p) - {root}:
            common = p
            for v in variables(p):
                common = common.gcd(p.derivative(v))
                if common.is_constant():
                    break
            p = p // common
    if not p or variables(p) - {root}:
        return None
    q = fmpz_poly()
    for e, c in p.to_dict().items():
        q[e[root]] = c
    if q.degree() > 0:
        q = q // q.gcd(q.derivative())
    return q


def equation(eqs, free, root, limit=6):
    order = sorted(range(len(eqs)), key=lambda j: (len(eqs[j][0]), len(eqs[j][1]), j))
    frontier = {frozenset([root]): ()}
    seen = set()
    output = None
    for level in range(1, limit + 1):
        more = {}
        for known, steps in frontier.items():
            present = {k for _, k in steps}
            for j in order:
                if j in present:
                    continue
                s, p, _ = eqs[j]
                diff = s - known
                if not diff:
                    chain = []
                    for var, k in reversed(steps):
                        if var in s:
                            chain.append((var, k))
                            s = s | eqs[k][0]
                    if root not in s or (j, tuple(chain)) in seen:
                        continue
                    seen.add((j, tuple(chain)))
                    result = reduce_chain(p, eqs, chain, root)
                    if result is None:
                        continue
                    if output:
                        old = output["poly"]
                        g = old.gcd(result)
                        if g.degree() == old.degree():
                            continue
                        result = g
                    if output is None:
                        output = dict(chord=free[root], returns=[])
                    output["poly"] = result
                    output["returns"].append(
                        dict(
                            start=eqs[j][2],
                            eliminating=[(free[var], eqs[k][2]) for var, k in chain],
                        )
                    )
                    if result.degree() <= 1:
                        return output
                elif len(diff) == 1 and s & known:
                    var = next(iter(diff))
                    more.setdefault(known | diff, steps + ((var, j),))
        if output or not more:
            break
        frontier = dict(list(more.items())[:50])
    return output


def exclusions(poly, depth=18):
    """Enclose all roots on [0,4] by retaining every unsigned Bernstein cell."""
    from fold_square import _bernstein, _bisect

    scaled = fmpz_poly([int(c) * 4**j for j, c in enumerate(poly)])
    stack = [(0, 1 << depth, _bernstein(scaled))]
    excluded = []
    while stack:
        a, b, row = stack.pop()
        if min(row) > 0 or max(row) < 0:
            if excluded and excluded[-1][1] == a:
                a = excluded.pop()[0]
            excluded.append((a, b))
        elif b - a > 1:
            m = (a + b) // 2
            left, right = _bisect(row)
            stack.extend([(m, b, right), (a, m, left)])
    return [(4 * a / (1 << depth), 4 * b / (1 << depth)) for a, b in excluded]


def cover(faces):
    order = sorted(set().union(*map(set, faces)))
    if max(map(len, faces)) != 4 or len(order) > 18:
        return [], []
    free, eq = relations(faces, order, 4)
    proof = []
    bands = []
    for i, (a, b) in enumerate(free):
        record = equation(eq, free, i, 4)
        if not record:
            continue
        p = record.pop("poly")
        if p.degree() > 48:
            continue
        bands.extend((a, b, lo, hi) for lo, hi in exclusions(p))
        proof.append(dict(record, coefficients=list(map(int, p))))
    return bands, proof
