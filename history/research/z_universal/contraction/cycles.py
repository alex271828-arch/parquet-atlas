"""Join whole face rows through their common oriented edges."""

from collections import defaultdict
from pentagon import V, U, rings, solve, rot, meet


def turn(s, i):
    return rot(s[0], i), rot(s[1], i)


def twins(a, b):
    return turn(b, -1), turn(a, 1)


def compatible(a, b):
    return a[0] == b[0] and all(meet(c, d) for c, d in zip(a[1], b[1]))


def edges(w):
    return zip(w, rot(w, 1))


def p_rows(covered_exception=False):
    for w in rings(covered_exception):
        solutions = list(solve(w))
        if solutions:

            def hull(j, k):
                return min(r[j][1][k][0] for r in solutions), max(
                    r[j][1][k][1] for r in solutions
                )

            yield tuple((v, tuple(hull(j, k) for k in range(len(v)))) for j, v in enumerate(w))


def angular(r):
    return tuple("".join(str({108: 5, 60: 3, 120: 6}[x]) for x in w) for w, _ in r)


def check(src):
    # A collar around Z says which sector the face across a given
    # edge presents at either endpoint. Propose the short base when
    # possible, then check every shared edge, including those on A.

    def side(r, i):
        a, b = r[i], r[(i + 1) % 4]
        return tuple(sorted((a[0][1], b[0][-1])))

    def flexible(z):
        return z in ((V, U), (U, U))

    claims = defaultdict(set)
    for k, rs in enumerate(src):
        for r in rs:
            tags = [0] * len(r)
            if k == 3:
                if flexible(side(r, 2)):
                    tags[2] = 1
                else:
                    if not (flexible(side(r, 1)) and flexible(side(r, 3))):
                        print("CONFLICT", angular(r))
                        return False
                    tags[1] = tags[3] = 1
            for j, (a, b) in enumerate(edges(r)):
                claims[a, b].add(tags[j])
    byword = defaultdict(set)
    for a, b in claims:
        byword[a[0], b[0]].add((a, b))
    for (a, b), tags in claims.items():
        if 1 not in tags:
            continue
        u, v = twins(a, b)
        for x, y in byword[u[0], v[0]]:
            if 0 in claims[x, y] and compatible(x, u) and compatible(y, v):
                print("MISMATCH", a, b, x, y)
                return False
    return True
