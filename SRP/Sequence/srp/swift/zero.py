"""Enumerate proper classes on a positive-defect map with zero hinge seeds.

The fold tree develops exact labelled poses, up to one global reflection.
The common geometry verifier checks the metric, embedding and visibility,
identifies congruent poses and restores both hands of chiral realizations.
"""

from collections import Counter
from functools import lru_cache

from flint import arb, ctx

from srp.exact.algebraic import A, add, cosine, cross, dot, scale, sine, sub

from .geometry import Geometry, polygon, radial, strict_center


def solve(surface):
    """Solve a sphere with dense vertex labels and no hinge parameters."""
    counts = Counter()
    with ctx.workprec(192):
        classes = FoldClasses(surface)
        tree = FoldTree(surface)
        for points in tree.poses(counts):
            counts["exact_leaves"] += 1
            if classes.submit(points):
                counts["admissible_leaves"] += 1
    records = classes.representatives()
    return {
        "route": "folds",
        "plan": tree.plan(),
        "interval_screen": True,
        "counts": dict(counts),
        "equivalence": "Unlabelled prescribed-face bodies up to rotations and translations; distinct mirror images separate.",
        "proper_count": len(records),
        "realizations": records,
        "global_search_complete": True,
        "status": "COMPLETE" if records else "EMPTY",
    }


# Each edge records the cosine and sine of the signed rotation between
# its incident face normals. The interval and exact searches use the
# same local frame, with X the first ray and Z its starting normal.
X = A(1), A(), A()
Z = A(), A(), A(1)
XB = arb(1), arb(0), arb(0)
ZB = arb(0), arb(0), arb(1)


class FoldTree:
    """Search exactly the sign choices left open by the interval screen."""

    def __init__(self, surface):
        self.faces = surface.faces
        self.order = _schedule(surface.corners)
        self.owner = surface.directed
        self.base = surface.base

    def plan(self):
        done, steps = set(), []
        for v, fan in self.order:
            steps.append({"vertex": v, "unknown_neighbors": sorted(set(fan) - done)})
            done.add(v)
        binary = sum(len(step["unknown_neighbors"]) == 3 for step in steps)
        return {
            "steps": steps,
            "binary_steps": binary,
            "extension_bound": 2**binary,
            "base_face": self.base,
        }

    def poses(self, counts):
        """Yield exact labelled poses, keeping one hand at the first star.

        Reflection exchanges the two lifts there. The final congruence
        check restores the second hand if the orbit is chiral.
        """
        tree = self._screen(counts)
        stack = [(0, {}, tree)] if tree else []
        cache = {}
        while stack:
            i, folds, node = stack.pop()
            if i == len(self.order):
                counts["fold_assignments"] += 1
                points = _develop(self.faces, self.base, self.owner, folds)
                if points is not None:
                    yield points
                continue
            v, fan = self.order[i]
            # At a fixed step, the known incident edges are independent
            # of the choices already made at other vertices.
            known = tuple(
                tuple(x.text() for x in folds[e]) for e in (_edge(v, w) for w in fan) if e in folds
            )
            key = (i, known)
            if key not in cache:
                cache[key] = list(_extensions(v, fan, folds))
            choices = cache[key]
            if not choices:
                counts["incompatible_stars"] += 1
            for j, extra in enumerate(choices if i else choices[:1]):
                if None in node or j in node:
                    stack.append((i + 1, folds | extra, node if None in node else node[j]))

    def _screen(self, counts):
        """Record surviving sign prefixes. None permits every suffix.

        A strictly impossible local star discards its branch. An index
        with an uncertain denominator requires exact arithmetic, so we
        mark its entire subtree for the exact pass.
        """
        tree = {}
        stack = [(0, {}, ())]
        while stack:
            i, folds, word = stack.pop()
            if i < len(self.order):
                v, fan = self.order[i]
                try:
                    choices = list(_extensions(v, fan, folds, balls=True))
                except UncertainPivot:
                    counts["uncertain_stars"] += 1
                else:
                    if not choices:
                        counts["interval_star_rejections"] += 1
                    for j, extra in enumerate(choices if i else choices[:1]):
                        stack.append((i + 1, folds | extra, word + (j,)))
                    continue
            node = tree
            for j in word:
                node = node.setdefault(j, {})
            node[None] = True
        return tree


class UncertainPivot(Exception):
    """The endpoint pair needs an exact decision before division."""


@lru_cache(None)
def _sector(n, balls):
    if balls:
        angle = arb(2) / n
        return -angle.cos_pi(), angle.sin_pi()
    return -cosine(2, n), sine(2, n)


def _edge(v, w):
    return (v, w) if v < w else (w, v)


def _schedule(fans):
    # Minimum remaining degree fixes a deterministic development order,
    # including which lift represents the two globally reflected searches.
    live = set(range(len(fans)))
    order = []
    while live:
        degree, v = min((len(live.intersection(fans[w])), w) for w in live)
        if degree > 3:
            raise ValueError("Expected k=0, found a nonempty 4-core")
        if degree:
            order.append((v, fans[v]))
        live.remove(v)
    return order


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
    den = 1 - c * c
    y = (dot(p, end) - c * p[0]) / den
    z = dot(p, cross(XB if isinstance(c, arb) else X, end)) / den
    return add(add(scale(a, p[0] - c * y), scale(b, y)), scale(cross(a, b), z))


def _cut_rays(ends, balls=False):
    """One representative per proper rotation class, including tangencies."""
    # Every pair of different cut labels is distinct by injectivity and
    # nonantipodal by the link path of length < pi. This is the only
    # denominator guard needed for a pair of chain endpoints.
    first = XB if balls else X
    for e in ends:
        den = 1 - e[0] * e[0]
        if balls:
            if not den > 0:
                raise UncertainPivot
        elif den.sign() <= 0:
            return
    b = ends[0]
    if len(ends) == 2:
        if b[0].overlaps(ends[1][0]) if balls else b[0] == ends[1][0]:
            yield (first, b)
        return
    # x,y,z are the consecutive pairwise dot products of three unit rays.
    x, y, z = (e[0] for e in ends)
    gram = 1 + 2 * x * y * z - x * x - y * y - z * z
    if balls:
        if gram < 0:
            return
        # Keep a nonnegative lower bound even after radius rounding at zero.
        gram = gram.nonnegative_part()
    elif gram.sign() < 0:
        return
    den = 1 - x * x
    foot = add(scale(first, (z - x * y) / den), scale(b, (y - x * z) / den))
    height = scale(cross(first, b), gram.sqrt() / den)
    yield first, b, add(foot, height)
    if balls or gram:
        yield first, b, sub(foot, height)


def _fold(axis, before, after):
    return dot(before, after), dot(axis, cross(before, after))


def _extensions(v, fan, folds, balls=False):
    # The order guarantees one to three unknown folds at this vertex.
    first = next(w for w in fan if _edge(v, w) not in folds)
    w = first
    cuts, ends, normals = [], [], []
    while True:
        cuts.append(_edge(v, w))
        w, ray, normal = _chain(v, fan, w, folds, balls)
        ends.append(ray)
        normals.append(normal)
        if w == first:
            break
    x, z = (XB, ZB) if balls else (X, Z)
    if len(cuts) == 1:
        if all(a.overlaps(b) for a, b in zip(ends[0], x)) if balls else ends[0] == x:
            yield {cuts[0]: _fold(x, normals[0], z)}
        return
    for rays in _cut_rays(ends, balls):
        before, after = {}, {}
        for i, a in enumerate(rays):
            j = (i + 1) % len(rays)
            after[i] = _transport(z, ends[i], a, rays[j])
            before[j] = _transport(normals[i], ends[i], a, rays[j])
        yield {e: _fold(rays[i], before[i], after[i]) for i, e in enumerate(cuts)}


def _develop(faces, base, owner, folds):
    """Fix one unit panel, then unfold the dual tree in exact coordinates."""
    points = dict(zip(faces[base], polygon(len(faces[base]))))
    normals = {base: Z}
    todo = [base]
    while todo:
        i = todo.pop()
        face = faces[i]
        for v, w in zip(face, face[1:] + face[:1]):
            j, k = owner[w, v]
            if j in normals:
                continue
            axis = sub(points[v], points[w])
            normals[j] = _rotate(normals[i], axis, folds[_edge(v, w)])
            transverse = cross(normals[j], axis)
            child = faces[j]
            for label, (x, y, _) in zip(child[k:] + child[:k], polygon(len(child))):
                p = add(points[w], add(scale(axis, x), scale(transverse, y)))
                if label in points and points[label] != p:
                    return None
                points[label] = p
            todo.append(j)
    return points


class FoldClasses(Geometry):
    """Zero uses the first coordinate for the reflection of a developed fold.

    The common incidence and closed-halfspace checks decide all poses
    left unresolved by supporting planes and strict radial certificates.
    """

    @staticmethod
    def mirror(xyz):
        return [(-x, y, z) for x, y, z in xyz]

    def strict_certificate(self, balls):
        if _supports(self.faces, balls):
            return "strict supporting facets verified on exact-containing coordinate balls"
        proof = (
            "strict kernel and single-winding links verified on exact-containing coordinate balls"
        )
        if radial(self.faces, self.links, balls):
            return proof
        for side in (1, -1):
            center = strict_center(self.faces, balls, side)
            if center is not None and radial(self.faces, self.links, balls, center):
                return proof
        return None


def _supports(faces, points):
    """A common strict orientation puts every off-face point inside."""
    side = None
    for f in faces:
        a, b, c = (points[v] for v in f[:3])
        n = cross(sub(b, a), sub(c, a))
        for i, q in enumerate(points):
            if i in f:
                continue
            h = dot(n, sub(a, q))
            if side is None:
                side = 1 if h > 0 else -1
            if not side * h > 0:
                return False
    return side is not None
