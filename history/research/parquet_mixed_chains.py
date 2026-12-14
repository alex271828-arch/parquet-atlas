"""Certify all degree-3/4 corner rings on the nine-sided face having a trivalent anchor.

Run with Python 3.10 and python-flint 0.9. An anchor fixes both adjacent
interior dihedrals. Propagate that fold through a chain of quadrivalent
spherical links until the next anchor, then join compatible chains in a cycle.
Arb overlap or an undecided strict inequality triggers exact QQbar arithmetic.
"""

import json
from collections import Counter, defaultdict
from functools import cache

from flint import ctx
from flint.types._gr import gr_complex_qqbar_ctx, gr_real_qqbar_ctx
from parquet_trivalent_ring import ANGLE, DEN, FACE, LABELS, MIXED_PAIRS, same_dihedral, stars, trig_ball


SIZE = len(FACE)
REAL = gr_real_qqbar_ctx.new()
COMPLEX = gr_complex_qqbar_ctx.new()


class Undecided(Exception):
    """Arb cannot decide the sign at the working precision."""


def edge_admits(a, b):
    return a == b or tuple(sorted((a, b))) in MIXED_PAIRS


@cache
def four_states(f):
    # Every angle is >= pi/3. Filter each prefix by the least possible tail.
    result = []
    for a in LABELS:
        if ANGLE[f] + ANGLE[a] + 2 * ANGLE[3] >= 2 * DEN:
            break
        for b in LABELS:
            partial = ANGLE[f] + ANGLE[a] + ANGLE[b]
            if partial + ANGLE[3] >= 2 * DEN:
                break
            for c in LABELS:
                total = partial + ANGLE[c]
                if total >= 2 * DEN:
                    break
                if 2 * max(ANGLE[n] for n in (f, a, b, c)) < total:
                    result.append((a, b, c))
    return result


@cache
def trig(n, exact):
    if not exact:
        return trig_ball(n)
    # Principal rational power exp(2*pi*i/n) at a primitive root of unity.
    root = COMPLEX(-1) ** (COMPLEX(2) / n)
    return -REAL(root.real), REAL(root.imag)


def positive(value, exact):
    if exact:
        return REAL.gt(value, 0)
    if value > 0:
        return True
    if value <= 0:
        return False
    raise Undecided


@cache
def tri_cos(f, adjacent, opposite, exact):
    cf, sf = trig(f, exact)
    ca, sa = trig(adjacent, exact)
    co, _ = trig(opposite, exact)
    return (co - cf * ca) / (sf * sa)


def quad_step(f, state, incoming, exact):
    """Return outgoing (cos,sin), or None for an improper spherical link.

    Let u,v be the unit rays of F at angle f, and let w,z make angles
    a with u and c with v, respectively; the required angle wz is b.
    Orient u,v to give normal k and use tangent direction v->u at v.
    The unit vector w has components (t,ell,h) in the basis
    (v,tangent,k). The unknown z has components (cos c,sin c*X,sin c*Y).
    Dot(w,z)=cos b gives ell*X+h*Y=p with X^2+Y^2=1. Strict convexity
    selects the solution with ell*Y-h*X>0. Of the other directed 3x3
    determinants, det(w,u,v)>0 follows from the incoming fold, det(u,v,z)
    has the sign of Y, and det(z,w,u) has the sign of the last expression.
    Thus the four rays form a strict convex quadrilateral in a hemisphere.
    """
    a, b, c = state
    cf, sf = trig(f, exact)
    ca, sa = trig(a, exact)
    cb, _ = trig(b, exact)
    cc, sc = trig(c, exact)
    x, y = incoming
    t = ca * cf + sa * x * sf
    ell = (ca - t * cf) / sf
    h = sa * y
    p = (cb - t * cc) / sc
    norm = ell * ell + h * h
    discriminant = norm - p * p
    if not positive(discriminant, exact):
        return None
    g = discriminant.sqrt()
    out_x = (ell * p - h * g) / norm
    out_y = (h * p + ell * g) / norm
    if not positive(out_y, exact):
        return None
    last_det = (cc * sf - sc * out_x * cf) * y - sc * out_y * x
    if not positive(last_det, exact):
        return None
    return out_x, out_y


@cache
def fold_steps(f, anchor, steps, exact):
    if not steps:
        left, right = anchor
        x = tri_cos(f, right, left, exact)
        return x, (1 - x*x).sqrt()
    incoming = fold_steps(f, anchor, steps[:-1], exact)
    if incoming is None:
        return None
    label, state = steps[-1]
    return quad_step(label, state, incoming, exact)


@cache
def chain_fold(i, path, exact, face=FACE):
    # Each actual proper prefix has already been checked in grow(). Reversing
    # a convex link swaps a,c and inverts the same transfer. Cancelling
    # adjacent inverse transfers avoids unnecessary nested algebraic extensions.
    reduced = []
    for k, state in enumerate(path[1:], 1):
        label = face[(i + k) % len(face)]
        if reduced and reduced[-1] == (label, state[::-1]):
            reduced.pop()
        else:
            reduced.append((label, state))
    return fold_steps(face[i], path[0], tuple(reduced), exact)


def build_chains(face=FACE):
    chains = defaultdict(list)
    checked = Counter()
    size = len(face)

    def grow(i, path, exact):
        try:
            fold = chain_fold(i, path, exact, face)
        except Undecided:
            checked["exact_convexity_fallbacks"] += 1
            exact = True
            fold = chain_fold(i, path, True, face)
        if fold is None:
            return
        length = len(path)
        f = face[(i + length) % size]
        for end in stars(f):
            if length == size and end != path[0]:
                continue
            if not edge_admits(path[-1][-1], end[0]):
                continue
            prediction = tri_cos(f, end[0], end[1], exact)
            if length == 1:
                left, right = path[0]
                match = same_dihedral((face[i], right, left), (f, end[0], end[1]))
            elif exact:
                match = prediction == fold[0]
            elif not fold[0].overlaps(prediction):
                match = False
            elif (prediction - fold[0]).is_zero():
                match = True
            else:
                checked["exact_dihedral_fallbacks"] += 1
                match = (tri_cos(f, end[0], end[1], True) ==
                         chain_fold(i, path, True, face)[0])
            if match:
                chains[i, path[0]].append((length, end, path[1:]))
        if length < size:
            for q in four_states(f):
                if edge_admits(path[-1][-1], q[0]):
                    checked["quadrivalent_propagations"] += 1
                    grow(i, path + (q,), exact)

    for i, f in enumerate(face):
        for anchor in stars(f):
            grow(i, (anchor,), False)
    return chains, checked


def anchored_rings(chains, face=FACE):
    rings = set()
    size = len(face)

    def extend(first_index, start, path, current):
        j = first_index + len(path)
        for length, end, intermediate in chains[j % size, current]:
            k = j + length
            extended = path + (current,) + intermediate
            if k == first_index + size and end == start:
                # Restore the fixed origin of FACE.
                r = extended[-first_index:] + extended[:-first_index] if first_index else extended
                rings.add(r)
            elif k < size:
                # The initial anchor is the least indexed trivalent vertex.
                extend(first_index, start, extended, end)

    for i, f in enumerate(face):
        for anchor in stars(f):
            extend(i, anchor, (), anchor)
    return rings


def reflect(pattern):
    return tuple(pattern[-j % SIZE][::-1] for j in range(SIZE))


def census():
    ctx.prec = 160
    chains, checked = build_chains()
    rings = anchored_rings(chains)
    if {reflect(r) for r in rings} != rings:
        raise ArithmeticError("Anchored rings are not reflection invariant")
    reps = sorted(r for r in rings if r <= reflect(r))
    counts = []
    for k in range(SIZE):
        oriented = [p for p in rings if sum(len(s) == 3 for s in p) == k]
        fixed = sum(p == reflect(p) for p in oriented)
        counts.append(dict(quadrivalent=k, oriented=len(oriented), reflection_fixed=fixed,
                           up_to_reflection=(len(oriented) + fixed)//2))
    return dict(face=FACE, matched_chains=sum(map(len, chains.values())),
                checks=dict(checked), by_quadrivalent_count=counts, anchored_survivors=reps)


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
