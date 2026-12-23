"""Rigorously enclose the folds around a marked regular polygon."""

from functools import lru_cache
from . import local_gram as iv
from .patch import check_arcs
from .phase import closed_walk_possible


class Indeterminate(Exception):
    """An interval division or branch bound prevents a geometric conclusion."""


def divide(a, b):
    if b[0] <= 0:
        raise Indeterminate
    fractions = [(x * iv.S, y) for x in a for y in b]
    return min(x // y for x, y in fractions), max(-(-x // y) for x, y in fractions)


@lru_cache(maxsize=8192)
def initial(n, p, q):
    c, s = iv.trig(n)
    cp, sp = iv.trig(p)
    cq, _ = iv.trig(q)
    # trig(n) is the interior angle. The turn between base tangents is its supplement.
    x = divide(iv.neg(iv.add(cq, iv.mul(cp, iv.neg(c)))), iv.mul(sp, s))
    x = iv.meet(x, iv.FULL)
    return x, iv.sqrt(iv.sub(iv.ONE, iv.square(x)))


@lru_cache(maxsize=65536)
def transition(word, state):
    n, p, q = word[0], word[1], word[-1]
    interior, s = iv.trig(n)
    c = iv.neg(interior)
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    x, z = state
    spx = iv.mul(sp, x)
    longitudinal = iv.neg(iv.add(iv.mul(spx, s), iv.mul(cp, c)))
    transverse = iv.sub(iv.mul(spx, c), iv.mul(cp, s))
    height = iv.mul(sp, z)
    if len(word) == 3:
        if longitudinal[0] > cq[1] or cq[0] > longitudinal[1]:
            return ()
        return ((divide(transverse, sq), divide(height, sq)),)
    a, b = iv.mul(sq, transverse), iv.mul(sq, height)
    d = iv.sub(iv.cosine(word[2]), iv.mul(cq, longitudinal))
    norm = iv.add(iv.square(a), iv.square(b))
    disc = iv.sub(norm, iv.square(d))
    if disc[1] < 0:
        return ()
    radius = divide(iv.sqrt(disc), norm)
    mid_x, mid_z = divide(iv.mul(d, a), norm), divide(iv.mul(d, b), norm)
    dx, dz = iv.mul(b, radius), iv.mul(a, radius)
    return ((iv.sub(mid_x, dx), iv.add(mid_z, dz)),
            (iv.add(mid_x, dx), iv.sub(mid_z, dz)))


def incompatible(x, y):
    return x[0] > y[1] or y[0] > x[1]


def trace(words, anchor, branch_limit):
    n = len(words)
    try:
        try:
            start = initial(*words[anchor])
        except iv.Impossible:
            return 0
        states = {start}
        for depth in range(n):
            w = words[(anchor + depth) % n]
            if len(w) > 4:
                return None
            following = set()
            for state in states:
                for x, z in transition(w, state):
                    if incompatible(x, iv.FULL) or incompatible(z, iv.FULL):
                        continue
                    x, z = iv.meet(x, iv.FULL), iv.meet(z, iv.FULL)
                    if depth + 1 == n and (incompatible(x, start[0]) or incompatible(z, start[1])):
                        continue
                    following.add((x, z))
                    if len(following) > branch_limit:
                        return None
            if not following:
                return depth + 1
            states = following
    except Indeterminate:
        return None
    return None


def collar_arcs(words):
    # Give every off-base ray its own unused endpoint at each base vertex.
    # Forgetting identifications away from the base only relaxes the constraints.
    arcs = {}
    n = len(words)
    fresh = n
    for i, w in enumerate(words):
        extra = len(w) - 2
        rays = [(i - 1) % n, *range(fresh, fresh + extra), (i + 1) % n]
        fresh += extra
        arcs[i] = [(rays[-1], rays[0], n)]
        arcs[i].extend(zip(rays, rays[1:], w[1:]))
    return arcs


def check_collar(words, *, branch_limit=128, gram_rounds=3, quadrant_bins=8):
    """Inspect one cyclic list of complete marked-face stars, retaining undecided cases."""
    words = tuple(map(tuple, words))
    n = len(words)
    if (n < 3 or any(not 3 <= len(w) <= 5 or w[0] != n
                     or any(type(k) is not int or k < 3 for k in w) for w in words)
            or any(w[-1] != words[(i + 1) % n][1] for i, w in enumerate(words))):
        return {"excluded": False, "reason": "unsupported_collar", "certificate": None}
    if quadrant_bins and not closed_walk_possible(words, quadrant_bins):
        certificate = {"test": "collar_phase_bins_v1", "quadrant_bins": quadrant_bins}
        return {"excluded": True, "reason": "no_closed_phase_walk", "certificate": certificate}
    anchored = [i for i, w in enumerate(words) if len(w) == 3]
    if anchored:
        both = (words, tuple((w[0], *w[:0:-1]) for w in words[::-1]))
        for orientation, oriented in enumerate(both):
            for i, w in enumerate(oriented):
                if len(w) != 3:
                    continue
                steps = trace(oriented, i, branch_limit)
                if steps is not None:
                    certificate = {"test": "anchored_collar_v1", "reverse": bool(orientation),
                                   "anchor": i, "steps": steps, "branch_limit": branch_limit}
                    return {"excluded": True, "reason": "no_fold_branch", "certificate": certificate}
    if gram_rounds:
        gram = check_arcs(collar_arcs(words), gram_rounds)
        if gram["excluded"]:
            certificate = dict(gram["certificate"], test="collar_gram_v1")
            return {"excluded": True, "reason": gram["reason"], "certificate": certificate}
    return {"excluded": False, "reason": "undecided", "certificate": None}


def replay_collar(words, certificate):
    """Check the recorded contradiction without searching for alternative certificates."""
    words = tuple(map(tuple, words))
    if certificate.get("test") == "collar_phase_bins_v1":
        return not closed_walk_possible(words, certificate["quadrant_bins"])
    if certificate.get("test") == "anchored_collar_v1":
        if certificate["reverse"]:
            words = tuple((w[0], *w[:0:-1]) for w in words[::-1])
        steps = trace(words, certificate["anchor"], certificate["branch_limit"])
        return steps is not None and steps == certificate["steps"]
    if certificate.get("test") == "collar_gram_v1":
        result = check_arcs(collar_arcs(words), certificate["rounds"])
        return result["excluded"] and result["reason"] == certificate["reason"]
    return False
