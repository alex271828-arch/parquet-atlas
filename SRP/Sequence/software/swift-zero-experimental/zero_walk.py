"""Finite placements of a single rigid face followed by panels and trilaterations."""
from functools import lru_cache

import runtime
import spanning_one
import structural
import symbolic_plan
from one_parameter.geometry import add, sub, mul, dot, cross, norm, enclosure


def plan_walk(faces):
    """Take the first spanning base, preferring a largest face. No hinge search."""
    data = dict(structural.prepare(faces), hinges=[])
    if data["conflicts"]:
        raise ValueError("Conflicting prescribed chords")
    for tried, base in enumerate(sorted(range(len(faces)), key=lambda i: -len(faces[i])), 1):
        plan = structural.from_base(faces, base, data)
        if plan["complete"]:
            spanning_one._narrow_pivots(data, faces[base], plan)
            plan.update(bases_tried=tried, input_face_sha256=symbolic_plan._face_digest(faces))
            spanning_one._check_finite(faces, plan)
            return plan
    return None


@lru_cache(None)
def weights(size, anchors, target):
    """Affine coordinates in the plane of a unit regular polygon."""
    local = runtime.panel(size)
    a, b, c = (local[i] for i in anchors)
    u, v, w = sub(b, a), sub(c, a), sub(local[target], a)

    def det(p, q):
        return p[0]*q[1] - p[1]*q[0]

    den = det(u, v)
    return det(w, v)/den, det(u, w)/den


def edge(a, b):
    return (a, b) if a < b else (b, a)


def compile_walk(faces, plan):
    """Bind every distance test to the step that first knows both endpoints."""
    known = set(faces[plan["base_face"]])
    req = {pair: values[0] for pair, values in runtime._req(faces).items()}
    program = []
    for step in plan["steps"]:
        abc = step["anchors"]
        if step["kind"] == "panel":
            f = faces[step["face"]]
            indices = tuple(f.index(i) for i in abc)
            added = set(f) - known
            if added != set(step["added"]):
                raise ValueError("Panel coverage error")
            coefficients = [(i, *weights(len(f), indices, f.index(i))) for i in sorted(added)]
            op = dict(anchors=abc, panel=coefficients)
        else:
            i = step["vertex"]
            added = {i}
            radii = [req[edge(i, j)] for j in abc]
            witness = next((w for w in sorted(known - set(abc))
                            if all(edge(w,j) in req and req[edge(w,j)] == r
                                   for j,r in zip(abc, radii))), None)
            if witness is not None:
                step["reflection_witness"] = witness
            op = dict(anchors=abc, vertex=i, radii=radii, witness=witness,
                      first=step["sign"] == 0)
        known.update(added)
        op["tests"] = [(a,b,r) for (a,b),r in req.items()
                       if (a in added or b in added) and a in known and b in known]
        program.append(op)
    return program


def boxes(op):
    """Enclose the same exact constants used for replay."""
    out = dict(op, tests=[(a,b,enclosure(r)) for a,b,r in op["tests"]])
    if "panel" in op:
        out["panel"] = [(i,enclosure(x),enclosure(y)) for i,x,y in op["panel"]]
    else:
        out["radii"] = list(map(enclosure, op["radii"]))
    return out


def lift(points, op, exact):
    """Fixed sign order in both arithmetics. None keeps a whole subtree."""
    a, b, c = (points[i] for i in op["anchors"])
    u, v = sub(b,a), sub(c,a)
    if "panel" in op:
        return [{i: add(a, add(mul(x,u), mul(y,v))) for i,x,y in op["panel"]}]

    i = op["vertex"]
    normal = cross(u,v)
    g = norm(normal)
    if exact:
        if not g:  # This triple was proved noncollinear for every proper completion.
            return []
    elif not g > 0:
        return None
    if op["witness"] is not None:
        # The other intersection is occupied by a distinct, already placed label.
        w = points[op["witness"]]
        return [{i: sub(w, mul(2*dot(normal,sub(w,a))/g, normal))}]

    ra, rb, rc = op["radii"]
    uu, uv, vv = norm(u), dot(u,v), norm(v)
    h, k = (ra+uu-rb)/2, (ra+vv-rc)/2
    radial = add(mul((h*vv-k*uv)/g,u), mul((k*uu-h*uv)/g,v))
    foot = add(a, radial)
    height = ra - norm(radial)
    if exact:
        if height.sign() < 0:
            return []
        if not height:
            return [{i: foot}]
    elif height < 0:
        return []
    # Clip after dividing. Rounding a ball across zero before sqrt
    # would give an indeterminate value even on a real tangent lift.
    h2 = height/g
    offset = mul((h2 if exact else h2.nonnegative_part()).sqrt(), normal)
    children = [{i: sub(foot,offset)}]
    # At the first lift the entire prefix is planar. Reflection pairs
    # the two full subtrees. Bank restores both proper classes if chiral.
    if not op["first"]:
        children.append({i: add(foot,offset)})
    return children


def survives(points, op, exact):
    for a,b,r in op["tests"]:
        value = norm(sub(points[a], points[b]))
        if exact:
            if value != r:
                return False
        elif not value.overlaps(r):
            return False
    return True


def screen(points, program, depth, stats):
    """Return a subtree by child index. True means replay *all* descendants."""
    if depth == len(program):
        stats["interval_leaves"] += 1
        return True
    op = program[depth]
    children = lift(points, op, False)
    if children is None:
        stats["uncertain_pivots"] += 1
        return True
    if not children:
        stats["negative_heights"] += 1
    alive = {}
    for j, new in enumerate(children):
        q = points | new
        if not survives(q, op, False):
            stats["interval_chord_rejections"] += 1
            continue
        subtree = screen(q, program, depth+1, stats)
        if subtree:
            alive[j] = subtree
    return alive


def poses(faces, plan, intervals, stats):
    """Replay surviving paths with qqbar, including every uncertain prefix."""
    start = runtime.initial(faces, plan["base_face"])
    program = compile_walk(faces, plan)
    tree = True
    if intervals:
        bounds = {v: tuple(map(enclosure,p)) for v,p in start.items()}
        tree = screen(bounds, list(map(boxes,program)), 0, stats)
    stack = [(start, 0, tree)] if tree else []
    while stack:
        points, depth, subtree = stack.pop()
        if depth == len(program):
            yield points
            continue
        op = program[depth]
        children = lift(points, op, True)
        if not children:
            stats["exact_impossible_pivots"] += 1
        for j in reversed(range(len(children))):
            if subtree is not True and j not in subtree:
                continue
            q = points | children[j]
            if not survives(q, op, True):
                stats["exact_chord_rejections"] += 1
                continue
            stack.append((q, depth+1, True if subtree is True else subtree[j]))
