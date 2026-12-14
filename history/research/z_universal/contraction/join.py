"""Require an adjacent collar at each side, and mark every Z side."""

from collections import defaultdict
from cycles import turn, twins, compatible, edges
from pentagon import V, U, P, FACES, sides, meet, rot


def fixed_point(ps, exception=None, trace=False):
    stages = []
    while True:
        # Use a fixed occurrence of a covering P as the label of a vertex.
        # Other incident faces use rotations of this SAME label. A second
        # pentagon at that vertex has its own compatible description.
        base = {a for r in ps for a in r}
        stations = {turn(a, j) for a in base for j in range(len(a[0]))}
        if exception:
            from exception import uncovered

            extra = list(uncovered(exception, base))
            if not extra:
                return [set() for _ in FACES], stages
            stations.update(turn(s, i) for s in extra for i in range(len(exception)))
        byword = defaultdict(set)
        for a in stations:
            byword[a[0]].add(a)
        same = {a: {b for b in byword[a[0]] if compatible(a, b)} for a in stations}
        valid = {
            a
            for a in stations
            if all(same[turn(a, j)] & base for j, k in enumerate(a[0]) if k == P)
        }

        def edge_ok(a, b):
            return (
                (a[0][1], b[0][-1]) in sides
                and meet(a[1][1], b[1][0])
                and (P in a[0] or P in b[0])
            )

        nexts = {
            (a, x): {b for b in valid if b[0][0] == x and edge_ok(a, b)}
            for a in valid
            for x in [V, U, P]
        }
        # Across a P edge use an independent description, projected onto
        # the two incident vertex labels, which encloses the shared folds.
        pp = defaultdict(set)
        for r in ps:
            for a, b in edges(r):
                for u in same[a] & valid:
                    pp[u].update(same[b] & nexts[u, P])
        offer = {(a, b) for a in valid for x in (V, U) for b in nexts[a, x] if a[0][0] != P}
        prows = {(a, b) for a, rs in pp.items() for b in rs}

        def support(edge):
            return twins(*edge) in source

        # Keep only edges which extend around a whole face.
        def extends(a, b):
            if a[0][0] == P:
                return True
            for f in (
                (V, V, V),
                (V, U, V, U),
                (U, V, U, V),
                (V, V, U, U),
                (V, U, U, V),
                (U, U, V, V),
                (U, V, V, U),
            ):
                if f[:2] != (a[0][0], b[0][0]):
                    continue
                if len(f) == 3:
                    if succ[b, f[2]] & pred[a, f[2]]:
                        return True
                else:
                    for c in succ[b, f[2]]:
                        if succ[c, f[3]] & pred[a, f[3]]:
                            return True
            return False

        source = offer | prows
        while True:
            source = {e for e in source if support(e)}
            succ = defaultdict(set)
            pred = defaultdict(set)
            for a, b in source:
                succ[a, b[0][0]].add(b)
                pred[b, a[0][0]].add(a)
            new = {e for e in source if extends(*e)}
            if len(new) == len(source):
                break
            source = new

        # Each P row must have a compatible choice at all five corners.
        def feasible(r):
            for start in same[r[0]] & valid:
                domain = {start}
                for a in r[1:]:
                    domain = {b for v in domain for b in (succ[v, P] & same[a])}
                    if not domain:
                        break
                if domain & pred[start, P]:
                    return True
            return False

        kept = {r for r in ps if feasible(r)}
        stages.append([len(ps), len(valid), len(source)])
        if trace:
            print(stages[-1], flush=True)
        if kept == ps:
            break
        ps = kept
    # Test words at the final support fixed point.
    rows = [ps]
    for f in FACES[1:]:

        def visit(r):
            if len(r) == len(f):
                if (r[-1], r[0]) in source:
                    yield min(rot(r, i) for i in range(len(f)) if rot(f, i) == f)
                return
            for b in succ[r[-1], f[len(r)]]:
                if P not in b[0] and any(P not in a[0] for a in r):
                    continue
                yield from visit(r + (b,))

        rows.append({r for a in valid if a[0][0] == f[0] for r in visit((a,))})
    return rows, stages
