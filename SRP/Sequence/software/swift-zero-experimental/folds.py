"""Exact signed-fold development for the k=0 case of research/srp_hinges.tex.

Each free corner can be solved in its own frame. We join those calculations
by storing an oriented rotation on each marked edge. Only the final dual
development needs one common frame for the whole surface.
"""
from functools import lru_cache
from math import lcm

from flint import arb
import runtime
from runtime import A
from trivalent_metric import add, sub, scale, cross, cosine, sine, panel
from one_parameter.geometry import dot


X = A(1), A(), A()
Z = A(), A(), A(1)
XB = arb(1), arb(0), arb(0)
ZB = arb(0), arb(0), arb(1)


class UncertainPivot(Exception):
    """The endpoint pair needs an exact decision before division."""


@lru_cache(None)
def _sector(n, balls):
    if balls:
        angle = arb(2)/n
        return -angle.cos_pi(), angle.sin_pi()
    return -cosine(2,n), sine(2,n)


def _edge(v, w):
    return (v, w) if v < w else (w, v)


def _schedule(faces):
    # For a positively oriented face through v, the angle from its
    # successor ray to its predecessor ray has the face normal as axis.
    fans = {}
    owner = {}
    for i, face in enumerate(faces):
        for j, v in enumerate(face):
            w = face[(j+1) % len(face)]
            fans.setdefault(v, {})[w] = face[j-1], len(face)
            owner[v,w] = i
    unit = lcm(*map(len, faces))
    for fan in fans.values():
        if len(fan) < 3 or sum(unit - 2*(unit//n) for _, n in fan.values()) >= 2*unit:
            raise ValueError('Expected minimum degree three and strictly positive defects')
    live = set(fans)
    order = []
    while live:
        degree, v = min((len(live.intersection(fans[w])), w) for w in live)
        if degree > 3:
            raise ValueError('Expected k=0, found a nonempty 4-core')
        if degree:
            order.append((v, fans[v]))
        live.remove(v)
    return order, owner


def _rotate(normal, axis, fold):
    # The normal is perpendicular to the unit axis. This fold takes the
    # normal of the face using w->v to that of the face using v->w about
    # v->w. At w both the axis and face order reverse, preserving (c,s).
    c, s = fold
    return add(scale(normal, c), scale(cross(axis, normal), s))


def _chain(v, fan, w, folds, balls):
    """Develop sectors from one unknown fold up to the next, starting at X,Z."""
    ray, normal = (XB, ZB) if balls else (X, Z)
    while True:
        w, n = fan[w]
        c, s = _sector(n, balls)
        ray = add(scale(ray, c), scale(cross(normal, ray), s))
        edge = _edge(v, w)
        if edge not in folds:
            return w, ray, normal
        normal = _rotate(normal, ray, folds[edge])


def _transport(p, end, a, b):
    """Proper rotation sending (X,end) to (a,b), with equal pair Gram."""
    c = end[0]
    den = 1 - c*c
    y = (dot(p,end) - c*p[0]) / den
    z = dot(p,cross(XB if isinstance(c,arb) else X,end)) / den
    return add(add(scale(a, p[0] - c*y), scale(b, y)), scale(cross(a,b), z))


def _cut_rays(ends, balls=False):
    """One representative per proper rotation class, including tangencies."""
    # Every pair of different cut labels is distinct by injectivity and
    # nonantipodal by the link path of length < pi. This is the only
    # denominator guard needed for a pair of chain endpoints.
    first = XB if balls else X
    for e in ends:
        den = 1 - e[0]*e[0]
        if balls:
            if not den > 0:
                raise UncertainPivot
        elif den.sign() <= 0:
            return
    b = ends[0]
    if len(ends) == 2:
        if (b[0].overlaps(ends[1][0]) if balls else b[0] == ends[1][0]):
            yield (first, b)
        return
    # x,y,z are the consecutive pairwise dot products of three unit rays.
    x,y,z = (e[0] for e in ends)
    gram = 1 + 2*x*y*z - x*x - y*y - z*z
    if balls:
        if gram < 0:
            return
        # Keep a nonnegative lower bound even after radius rounding at zero.
        gram = gram.nonnegative_part()
    elif gram.sign() < 0:
        return
    den = 1 - x*x
    foot = add(scale(first, (z-x*y)/den), scale(b, (y-x*z)/den))
    height = scale(cross(first,b), gram.sqrt()/den)
    yield first, b, add(foot, height)
    if balls or gram:
        yield first, b, sub(foot, height)


def _fold(axis, before, after):
    return dot(before, after), dot(axis, cross(before, after))


def _extensions(v, fan, folds, balls=False):
    # The order guarantees one to three unknown folds at this vertex.
    first = next(w for w in fan if _edge(v,w) not in folds)
    w = first
    cuts, ends, normals = [], [], []
    while True:
        cuts.append(_edge(v,w))
        w, ray, normal = _chain(v, fan, w, folds, balls)
        ends.append(ray)
        normals.append(normal)
        if w == first:
            break
    x, z = (XB,ZB) if balls else (X,Z)
    if len(cuts) == 1:
        if (all(a.overlaps(b) for a,b in zip(ends[0],x)) if balls else ends[0] == x):
            yield {cuts[0]: _fold(x, normals[0], z)}
        return
    for rays in _cut_rays(ends, balls):
        before, after = {}, {}
        for i, a in enumerate(rays):
            j = (i+1) % len(rays)
            after[i] = _transport(z, ends[i], a, rays[j])
            before[j] = _transport(normals[i], ends[i], a, rays[j])
        yield {e: _fold(rays[i], before[i], after[i]) for i, e in enumerate(cuts)}


def _develop(faces, owner, folds):
    """Fix one unit panel, then unfold the dual tree in exact coordinates."""
    base = max(range(len(faces)), key=lambda i: len(faces[i]))
    points = {v: (x,y,A()) for v,(x,y) in zip(faces[base], panel(len(faces[base])))}
    normals = {base: Z}
    todo = [base]
    while todo:
        i = todo.pop()
        face = faces[i]
        for v, w in zip(face, face[1:] + face[:1]):
            j = owner[w,v]
            if j in normals:
                continue
            axis = sub(points[v], points[w])
            normals[j] = _rotate(normals[i], axis, folds[_edge(v,w)])
            transverse = cross(normals[j], axis)
            child = faces[j]
            k = child.index(w)
            for label, (x,y) in zip(child[k:] + child[:k], panel(len(child))):
                p = add(points[w], add(scale(axis, x), scale(transverse, y)))
                if label in points and points[label] != p:
                    return None
                points[label] = p
            todo.append(j)
    return points


def plan(faces):
    """The order and branching bound depend only on the edge graph."""
    order, _ = _schedule(faces)
    done, steps = set(), []
    for v, fan in order:
        cuts = sorted(set(fan) - done)
        steps.append(dict(vertex=v, unknown_neighbors=cuts))
        done.add(v)
    binary = sum(len(step["unknown_neighbors"]) == 3 for step in steps)
    return dict(steps=steps, binary_steps=binary, extension_bound=2**binary,
                base_face=max(range(len(faces)), key=lambda i: len(faces[i])))


def _screen(order, one_hand, stats):
    """Keep every possible word in a trie. An uncertain cut keeps its whole suffix."""
    tree = {}
    stack = [(0, {}, ())]
    while stack:
        i, folds, word = stack.pop()
        if i < len(order):
            v, fan = order[i]
            try:
                choices = list(_extensions(v, fan, folds, balls=True))
            except UncertainPivot:
                if stats is not None:
                    stats["uncertain_stars"] += 1
            else:
                if not choices and stats is not None:
                    stats["interval_star_rejections"] += 1
                if one_hand and i == 0:
                    choices = choices[:1]
                for j, extra in enumerate(choices):
                    stack.append((i+1, folds | extra, word+(j,)))
                continue
        node = tree
        for j in word:
            node = node.setdefault(j,{})
        node[None] = True
    return tree


def poses(faces, *, one_hand=False, stats=None, intervals=False):
    """Yield exact labelled placement candidates.

    Input labels are normalized to consecutive integers. The caller checks
    final metric consistency, embedding, visibility and equivalence. No
    resource limit or unresolved arithmetic is interpreted as exclusion.
    """
    _, oriented = runtime.normalize([list(f) for f in faces])
    order, owner = _schedule(oriented)
    tree = _screen(order, one_hand, stats) if intervals else {None:True}
    stack = [(0, {}, tree)] if tree else []
    cache = {}
    while stack:
        i, folds, node = stack.pop()
        if i == len(order):
            if stats is not None:
                stats["fold_assignments"] += 1
            points = _develop(oriented, owner, folds)
            if points is not None:
                yield points
            continue
        v, fan = order[i]
        # A star depends only on its own known folds. Disconnected choices
        # elsewhere can leave exactly the same local problem.
        known = tuple(tuple(x.text() for x in folds[e]) for e in
                      (_edge(v,w) for w in fan) if e in folds)
        key = (i, known)
        if key not in cache:
            cache[key] = list(_extensions(v, fan, folds))
        choices = cache[key]
        if not choices and stats is not None:
            stats["incompatible_stars"] += 1
        if one_hand and i == 0:
            # The first star has no known folds. Reflection exchanges its
            # two lifts. The final proper-motion bank restores chiral pairs.
            choices = choices[:1]
        for j, extra in enumerate(choices):
            if None in node or j in node:
                stack.append((i+1, folds | extra, node if None in node else node[j]))
