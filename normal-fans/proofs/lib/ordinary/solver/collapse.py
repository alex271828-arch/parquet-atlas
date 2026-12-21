"""Weak link certificates from contracting vanishing walls in each chamber.

At a contracted wall insert a vertex into the corresponding side of the
reduced polar link. The two subarcs have the given lengths and the inserted
polar vertex has zero turning. This is independent of the existence of a
strict sphere after contracting the walls. See README.md for the argument.
"""

from fractions import Fraction


def contract(links, vanished, letters):
    out = []
    banks = {}
    for chamber, (word, walls) in enumerate(links):
        keep = [i for i, d in enumerate(walls) if d not in vanished]
        if len(keep) < 3:
            return
        w = []
        for e in walls:
            banks.setdefault(e, []).append(chamber)
        for i in keep:
            angle = Fraction(1, word[i])
            if walls[i - 1] in vanished:
                # A maximal run longer than one is impossible: the sum of
                # three polar sides is at least pi on this alphabet.
                if walls[i - 2] in vanished:
                    return
                angle += Fraction(1, word[i - 1]) - Fraction(1, 2)
            if angle.numerator != 1 or angle.denominator not in letters:
                return
            w.append(angle.denominator)
        out.append((tuple(w), tuple(walls[i] for i in keep)))
    if not vanished or not vanished <= banks.keys():
        return
    if any(len(pair) != 2 or pair[0] == pair[1] for pair in banks.values()):
        return
    if len(set(map(tuple, banks.values()))) != len(banks):
        return
    return out


def compact(links):
    ids = sorted({e for w, r in links for e in r})
    order = {e: j for j, e in enumerate(ids)}
    return [(w, tuple(order[e] for e in r)) for w, r in links], ids
