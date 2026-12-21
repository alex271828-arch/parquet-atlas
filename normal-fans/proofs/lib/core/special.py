"""Geometric constructors and all placements by turns and straight paths.
The ordinary comparison has a second implementation in compare.cpp.
"""
from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]


def models():
    # Load the project constructors under separate names, without changing sys.path.
    p = run_path(str(ROOT / "models/caps.py"))
    mixed = run_path(str(ROOT / "models/mixed12.py"))
    for m, y in ((12, 4), (16, 4), (20, 4), (20, 5)):
        yield f"cap-{m}-{y}", p["darts"](p["cap"](m, y))
    yield "mixed-12-parallel", mixed["darts"](False)
    yield "mixed-12-crossed", mixed["darts"](True)
    yield "mixed-30", p["darts"](p["roofs"]())


class Fan:
    def __init__(self, rows):
        rows = tuple(rows)
        self.k, nxt, self.opp = zip(*rows)
        self.darts = range(len(rows))
        if (sorted(nxt) != list(self.darts) or
                any(o not in self.darts or o == d or self.opp[o] != d
                    for d, o in enumerate(self.opp))):
            raise ValueError("Invalid dart permutations")
        self.rings = []
        self.node = [-1] * len(rows)
        for d in self.darts:
            if self.node[d] != -1:
                continue
            ring = []
            e = d
            while self.node[e] == -1:
                ring.append(e)
                self.node[e] = len(self.rings)
                e = nxt[e]
            if min(self.k[i] for i in ring) < 3 or sum(
                    Fraction(1, self.k[i]) for i in ring) != 1:
                raise ValueError("Invalid node angles")
            self.rings.append(tuple(ring))
        self.chambers = 2 + len(rows) // 2 - len(self.rings)


class Target(Fan):
    def __init__(self, rows):
        super().__init__(rows)
        self.turn = [{}, {}]
        for ring in self.rings:
            for i, d in enumerate(ring):
                angle = Fraction(0)
                for e in ring[i + 1:] + ring[:i]:
                    angle += Fraction(1, self.k[e])
                    if angle > Fraction(1, 2):
                        break
                    if angle.numerator == 1:
                        self.turn[0][d, angle.denominator] = e
                        self.turn[1][e, angle.denominator] = d

        # paths[d][e] records the interior nodes of the straight path starting
        # with dart d and arriving opposite dart e, as a bit set.
        self.paths = [{} for _ in self.darts]
        for d in self.darts:
            origin = 1 << self.node[d]
            inside, h = 0, d
            while h is not None:
                e = self.opp[h]
                bit = 1 << self.node[e]
                if (origin | inside) & bit:
                    break
                self.paths[d][e] = inside
                inside |= bit
                h = self.turn[0].get((e, 2))

    @cache
    def placements(self, word, flip):
        turn = self.turn[flip]
        choices = []
        for d in self.darts:
            rays = [d]
            for k in word[1:]:
                e = turn.get((rays[-1], k))
                if e is None:
                    break
                rays.append(e)
            else:
                if turn.get((rays[-1], word[0])) == d:
                    choices.append((1 << self.node[d], tuple(rays)))
        return choices

    def embedding(self, a, flip):
        """Return the first target dart of each old dart, or None."""
        options = []
        for ring in a.rings:
            choices = self.placements(tuple(a.k[d] for d in ring), flip)
            if not choices:
                return None
            options.append(choices)

        # Visit constrained nodes first. Order affects speed only.
        order = []
        todo = set(range(len(a.rings)))
        while todo:
            def cost(i):
                fixed = sum(a.node[a.opp[d]] not in todo for d in a.rings[i])
                return -fixed, len(options[i]), i

            i = min(todo, key=cost)
            order.append(i)
            todo.remove(i)

        image = [None] * len(a.k)

        def visit(j, used):
            if j == len(order):
                return tuple(image)
            i = order[j]
            ring = a.rings[i]
            for bit, rays in options[i]:
                if bit & used:
                    continue
                taken = used | bit
                for d, ray in zip(ring, rays):
                    aim = image[a.opp[d]]
                    if aim is not None:
                        mask = self.paths[ray].get(aim)
                        if mask is None or mask & taken:
                            break
                        taken |= mask
                else:
                    for d, ray in zip(ring, rays):
                        image[d] = ray
                    result = visit(j + 1, taken)
                    if result is not None:
                        return result
                    for d in ring:
                        image[d] = None
            return None

        return visit(0, 0)
