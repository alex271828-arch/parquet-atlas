"""Whole first-layer face words and exact spoke folds for an anchored seed.

At seed vertex i a belt star lists its sectors in order between the incoming
and outgoing seed edges.  Edge-face words run from i to i+1. A corner-only
face starts at its seed vertex and follows its incoming spoke first.
"""

from functools import cache

from flint import ctx

from parquet_face_domains import get_catalogue
from parquet_hp_outer import ball
from parquet_mixed_chains import Undecided, fold_steps, tri_cos, trig


def _corner_words(label):
    return get_catalogue().corner_words(label)


def _edge_words(a, b):
    return get_catalogue().edge_words(a, b)


@cache
def _fold(key, exact):
    if exact:
        seed, star, path = key
        reduced = []
        for label, state in path:
            if reduced and reduced[-1] == (label, state[::-1]):
                reduced.pop()
            else:
                reduced.append((label, state))
        if len(reduced) < len(path):
            # Reversing a strict spherical link inverts its fold transfer.
            # First certify every strict inequality on the unreduced path,
            # so cancellation cannot hide a fold outside its open domain.
            with ctx.workprec(192):
                try:
                    certified = fold_steps(*key, False)
                except Undecided:
                    certified = fold_steps(*key, True)
            if certified is None:
                raise ValueError("Seed dihedral exits the strict convex link interval")
            return _fold((seed, star, tuple(reduced)), True)
    try:
        value = fold_steps(*key, exact)
    except Undecided:
        value = fold_steps(*key, True)
        if value is not None:
            return ball(value[0])
    if value is None:
        raise ValueError("Seed dihedral exits the strict convex link interval")
    return value[0]


@cache
def _quad_spokes(f, state, incoming_key, outgoing_key, exact):
    incoming = _fold(incoming_key, exact)
    outgoing = _fold(outgoing_key, exact)
    cf, sf = trig(f, exact)
    ca, sa = trig(state[0], exact)
    cb, sb = trig(state[1], exact)
    cc, sc = trig(state[2], exact)
    # The two diagonals in the spherical link f,a,b,c are seen both from
    # the seed sector and from the opposite corner.
    return ((cf*cc + sf*sc*outgoing - ca*cb)/(sa*sb),
            (cf*ca + sf*sa*incoming - cc*cb)/(sc*sb))


def layer_word_domains(belt, catalogue):
    """Whole-face choices on the edges and at the quadrivalent corners."""
    edges = tuple(catalogue.edge_words(s[-1], belt[(i+1) % len(belt)][0])
                  for i, s in enumerate(belt))
    corners = tuple(catalogue.corner_words(s[1]) if len(s) == 3 else ((),) for s in belt)
    return edges, corners


def layer_cycle(face, belt):
    """Return (edge_word_domains, corner_word_domains, spoke_cosines).

    An entry of spoke_cosines is (incoming, outgoing) in exact real
    algebraic numbers. A trivalent corner has one shared spoke, so its
    cosines coincide and its corner-word domain is the singleton ((),).
    """
    spokes = layer_spokes(face, belt)
    return (*layer_word_domains(belt, get_catalogue()), spokes)


def layer_cycle_balls(face, belt):
    """Outward Arb enclosures for a belt from the certified anchored census.

    This version may reject an inconsistent cycle when the two enclosures
    at a midpoint are disjoint. It relies on the input census for equality
    in case of overlap. layer_cycle independently certifies that equality.
    """
    with ctx.workprec(192):
        spokes = layer_spokes(face, belt, exact=False)
        return (*layer_word_domains(belt, get_catalogue()), spokes)


def layer_spokes(face, belt, exact=True):
    n = len(face)
    if n != len(belt) or any(len(s) not in (2, 3) for s in belt):
        raise ValueError("Expected one three- or four-valent star per seed vertex")
    anchors = [i for i, state in enumerate(belt) if len(state) == 2]
    if not anchors:
        raise ValueError("The seed requires at least one trivalent anchor")

    # Propagate from both anchors to a common midpoint. Taking the long way
    # through a pair of inverse quadrilateral transfers can needlessly
    # introduce and then eliminate a high-degree algebraic extension.
    edge_keys = [None] * n
    for left, right in zip(anchors, anchors[1:] + [anchors[0]+n]):
        middle = (left + right - 1) // 2
        for anchor, step, first_edge in ((left, 1, left), (right, -1, right-1)):
            seed = face[anchor % n]
            star = tuple(belt[anchor % n])[::step]
            path = ()
            for e in range(first_edge, middle+step, step):
                if e != first_edge:
                    i = (e if step == 1 else e+1) % n
                    path += ((face[i], tuple(belt[i])[::step]),)
                key = seed, star, path
                fold = _fold(key, exact)
                prior = edge_keys[e % n]
                if prior is not None:
                    other = _fold(prior, exact)
                    if (fold != other if exact else not fold.overlaps(other)):
                        raise ValueError("Trivalent anchors give inconsistent seed dihedrals")
                if prior is None or (len(path), key) < (len(prior[2]), prior):
                    edge_keys[e % n] = key
    spokes = []
    for i, state in enumerate(map(tuple, belt)):
        if len(state) == 2:
            spoke = tri_cos(*state, face[i], exact)
            spokes.append((spoke, spoke))
        else:
            args = (face[i], state, edge_keys[i-1], edge_keys[i])
            reverse = (face[i], state[::-1], edge_keys[i], edge_keys[i-1])
            spokes.append(_quad_spokes(*args, exact) if args <= reverse else
                          _quad_spokes(*reverse, exact)[::-1])
    return tuple(spokes)
