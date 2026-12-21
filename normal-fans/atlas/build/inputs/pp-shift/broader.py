"""Optional extension of the two older families of operations."""

from solve import *
import paired


def extra(H, allow=("cap", "pairs", "8", "4", "square")):
    # two old reductions already applied
    protected = {
        i
        for i, s in enumerate(H.stars)
        if H.k[s[0]] == 4
        and all(H.word[H.cell[d]] in [(4, 6, 6), (3, 4, 3, 4)] for d in s)
    }
    square = {j for j, w in enumerate(H.word) if w == (3, 3, 3, 3)}
    quad = {}
    for i in protected:
        s = H.stars[i]
        if all(H.word[H.cell[d]] == (4, 6, 6) for d in s):
            chambers = {H.cell[d] for d in s}
            square |= chambers
            quad[mask(H.id[d] for d in s)] = chambers
    for d, v in enumerate(H.o):
        if d < v and all(H.k[t] == 6 for t in (d, v, H.n[d], H.n[v])):
            cells = [H.cell[d], H.cell[v]]
            n = H.word[cells[0]][0]
            if (
                n == 4
                and "4" in allow
                and all(
                    H.node[x] not in protected
                    for i in cells
                    for x in H.f[i]
                    if H.k[x] == 4
                )
            ):
                yield "open4", 1 << H.id[d]
            if n == 3:
                square.update(cells)
                quad[1 << H.id[d]] = set(cells)
    for m, cells in quad.items():
        if "square" in allow and any(
            H.cell[H.o[d]] not in square for i in cells for d in H.f[i]
        ):
            if len(cells) == 2:
                yield "axis", m
            else:
                (s,) = [
                    s
                    for s in H.stars
                    if len(s) == 4 and all(m >> H.id[d] & 1 for d in s)
                ]
                yield "axis", mask(H.id[d] for d in s[::2])
                yield "axis", mask(H.id[d] for d in s[1::2])
    for s in H.stars:
        if (
            H.k[s[0]] == 4
            and "8" in allow
            and all(H.word[H.cell[d]] == (4, 6, 8) for d in s)
        ):
            yield "bevel8", mask(H.id[d] for d in s if H.k[H.o[d]] == 6)
    # guard the pentagons and triangles
    if "pairs" in allow:
        for m in paired.only_iso(H):
            yield "pair", m
    if "cap" in allow:
        for s in H.stars:
            n = len(s)
            if n not in [3, 5] or not all(
                H.k[d] == n and H.word[H.cell[d]] == (n, 6, 6) for d in s
            ):
                continue
            adj = [H.cell[H.o[H.n[H.o[d]]]] for d in s]
            if n == 5 and any(
                H.word[j] in [(3, 3, 3, 3, 3), (3, 3, 4, 6)] for j in adj
            ):
                continue
            if n == 3 and any(
                H.word[j] in [(3, 3, 3), (3, 6, 6), (3, 3, 3, 3), (4, 6, 6)]
                for j in adj
            ):
                continue
            yield "cap" + str(n), mask(H.id[d] for d in s)
