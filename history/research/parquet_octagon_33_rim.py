"""Enclose the finite link completions on the exposed rim of the (3,3) belt."""
from fractions import Fraction
from functools import cache
from itertools import product
from math import ceil

from flint import arb

from parquet_hp_outer import neighbors, sin_from_cos
from parquet_layer_links import _interval_convex, angle, cross, dot
from parquet_octagon_55_windows import spoke_cosines
from parquet_octagon_anchored import FACE
from parquet_trivalent_ring import trig_ball


def rim_types(assignment):
    """Each vertex is (known labels, fold keys), in forward cyclic rim order."""
    panels, corners = assignment
    slots = []
    for i, (p, c) in enumerate(zip(panels, corners)):
        f = FACE[i]
        slots.append((c[1:], (f, int(f != FACE[i-1]))))
        slots.append((p[:1:-1], (f, int(f != FACE[(i+1) % len(FACE)]))))
    output = []
    for i, (path, _) in enumerate(slots):
        if len(path) == 1:
            continue
        output.extend(((a,), ()) for a in path[1:-1])
        labels, folds = [path[-1]], []
        j = i
        while True:
            j = (j+1) % len(slots)
            tail, key = slots[j]
            labels.append(tail[0])
            folds.append(key)
            if len(tail) > 1:
                break
        output.append((tuple(labels), tuple(folds)))
    return tuple(output)


def known_chain(labels, folds):
    c, s = trig_ball(labels[0])
    rays = [(arb(1),arb(0),arb(0)), (c,s,arb(0))]
    for label, d in zip(labels[1:], folds):
        before, u = rays[-2:]
        inward = tuple((a-c*b)/s for a,b in zip(before, u))
        normal = cross(before,u)
        h = sin_from_cos(d)/s
        c,s = trig_ball(label)
        rays.append(tuple(c*a+s*(d*b+h*e) for a,b,e in zip(u,inward,normal)))
    return rays


@cache
def extra_pairs(labels):
    budget = 2-sum(map(angle,labels))
    return tuple((a,b) for a,b in product((3,4,5), repeat=2) if angle(a)+angle(b)<budget)


def sector_menu(labels, folds, *, include_sines=False, finite_labels=None):
    """Enclose both free boundary folds of every strict convex completion.

    None denotes an unbounded or unresolved menu. A pair of labels consuming
    less than a half-turn can leave room for three further sectors.
    """
    if finite_labels is None and len(labels) < 2:
        return None
    budget = 2-sum(map(angle,labels))
    if finite_labels is None and budget > 1:
        return None
    if budget <= 0:
        return ()
    rays = known_chain(labels, folds)
    if _interval_convex(rays) is False:
        return ()
    u, v = rays[0], rays[-1]
    g = dot(u,v)
    if not (-1 < g and g < 1):
        # Unknown, including an end-ray coincidence.
        return None
    candidates = []
    first_c,first_s = trig_ball(labels[0])
    last_c,last_s = trig_ball(labels[-1])
    def add(a, left, b, right, single, left_ray, right_ray):
        row = (a,left,b,right,single)
        if include_sines:
            ls = dot(left_ray,cross(u,rays[1])) / (trig_ball(a)[1]*first_s)
            rs = dot(rays[-2],cross(v,right_ray)) / (last_s*trig_ball(b)[1])
            row += (ls,rs)
        candidates.append(row)

    # One missing sector joins the two end rays. Its index may be unbounded
    # towards a flat link; a wildcard in such a box cannot cause exclusion.
    if finite_labels is None:
        idx = 2*arb.pi() / (arb.pi()-g.acos())
        if not idx.is_finite():
            return None
        lo = max(3, int(idx.lower().ceil().unique_fmpz()))
        hi = int(idx.upper().floor().unique_fmpz())
        if budget < 1:
            hi = min(hi, ceil(2/(1-budget))-1)
        if hi-lo > 50:
            return None
        singles = range(lo, hi+1)
        pairs = extra_pairs(labels)
    else:
        # Enumerate the finite branches with one or two missing sectors only.
        # The caller must handle stars admitting three or more separately.
        singles = [n for n in finite_labels if len(labels) >= 2 and angle(n) < budget]
        pairs = ((a,b) for a,b in product(finite_labels,repeat=2)
                 if angle(a)+angle(b)<budget)
    for n in singles:
        c,s = trig_ball(n)
        if g.overlaps(c):
            left = (dot(rays[1],v)-first_c*c)/(first_s*s)
            right = (dot(rays[-2],u)-last_c*c)/(last_s*s)
            add(n,left,n,right,True,v,u)
    # Two missing sectors meet at the exterior intersection of their
    # two small circles on the unit sphere.
    denom = 1-g*g
    if not denom > 0:
        return None
    axis = cross(u,v)
    for a,b in pairs:
        p, ps = trig_ball(b)
        q, qs = trig_ball(a)
        alpha,beta = (p-g*q)/denom,(q-g*p)/denom
        mid = tuple(alpha*ui+beta*vi for ui,vi in zip(u,v))
        hsq = (1-dot(mid,mid))/denom
        if hsq < 0:
            continue
        h = hsq.nonnegative_part().sqrt()
        w = tuple(z+h*e for z,e in zip(mid,axis))
        if _interval_convex([*rays,w]) is False:
            continue
        left = (dot(rays[1],w)-first_c*p)/(first_s*ps)
        right = (dot(rays[-2],w)-last_c*q)/(last_s*qs)
        add(b,left,a,right,False,w,w)
    return tuple(candidates)


def menus_for(x):
    values = {f: spoke_cosines(f, 3, x) for f in set(FACE)}

    @cache
    def menu(vertex):
        labels, keys = vertex
        return sector_menu(labels, [values[f][k] for f,k in keys])
    return menu


def menus_pair(left, right):
    if left == () or right == ():
        return False
    if left is None or right is None:
        return True
    return any(b in neighbors(a) and x.overlaps(y)
               for _,_,a,x,_ in left for b,y,_,_,_ in right)


def edge_masks(assignments):
    """Bit mask of all assignments requiring a given consecutive pair."""
    masks = {}
    for i, assignment in enumerate(assignments):
        ring = rim_types(assignment)
        for pair in set(zip(ring, ring[1:]+ring[:1])):
            masks[pair] = masks.get(pair, 0) | 1 << i
    return sorted(masks.items(), key=lambda item: item[1].bit_count(), reverse=True)


def possible_box(x, masks, active):
    menu = menus_for(x)
    for (a,b), mask in masks:
        if active & mask and not menus_pair(menu(a), menu(b)):
            active &= ~mask
            if not active:
                break
    return active


def large_face_obstruction(x):
    """At a 12--12 panel a single equiangular sector cannot reach a mixed tip.

    This applies to triangle corner faces. At both tips the known sectors
    total 180 degrees. Two new sectors have total at most 168 degrees
    (a triangle and a pentagon). For a 12--12 gap larger than this, a
    single sector of label greater than 30 must span the whole gap. That
    same angle occurs at the other end of the corner triangle's rim edge.
    """
    from parquet_octagon_44_rim import gaps_at
    from parquet_trivalent_survey import FACES

    threshold = trig_ball(30)[0]
    assert max(max(word) for word in FACES) <= 30
    if not all(c < threshold for c in gaps_at(x)):
        return False
    _, mix6 = spoke_cosines(6, 3, x)
    _, mix12 = spoke_cosines(12, 3, x)
    for labels, folds in (((3,3,3), (mix6,mix12)), ((6,3), (mix12,))):
        rays = known_chain(labels, folds)
        if not dot(rays[0], rays[-1]) > threshold:
            return False
    return True


def rim_certificate(assignments):
    """Exclude assignments on a closed cover using necessary shared-edge tests."""
    from collections import Counter
    from flint import ctx
    from parquet_hp_window import quad_domain
    from parquet_mixed_chains import REAL
    from parquet_octagon_44_roots import root_ball

    start = Fraction(-5,32), Fraction(5,32)
    lo, hi = quad_domain(12, (3,3,3))
    assert REAL.lt(-REAL(5)/32,lo) and REAL.lt(hi,REAL(5)/32)
    split = Fraction(-154, 1000)
    triangles = sum(1 << i for i, (_,corners) in enumerate(assignments)
                    if all(c == (3,3,3) for c in corners))
    all_ids = (1 << len(assignments)) - 1
    masks = edge_masks(assignments)
    with ctx.workprec(160):
        assert large_face_obstruction(root_ball((start[0], split)))
        pending = [(start[0],split,all_ids & ~triangles,0),
                   (split,start[1],all_ids,0)]
        lengths = Fraction(0)
        leaves = Counter()
        while pending:
            left,right,active,depth = pending.pop()
            residue = possible_box(root_ball((left,right)), masks, active) if active else 0
            if not residue:
                lengths += right-left
                leaves[depth] += 1
                continue
            if depth >= 26:
                raise ArithmeticError(f"Unresolved rim at [{left}, {right}] for {residue.bit_count()} assignments")
            middle = (left+right)/2
            pending.extend(((left,middle,residue,depth+1),(middle,right,residue,depth+1)))
    assert lengths == start[1]-start[0]
    return {'assignments_tested': len(assignments),
            'closed_cover': list(map(str,start)), 'precision_bits': 160,
            'all_triangle_corner_orbits': triangles.bit_count(),
            'large_face_obstruction_interval': [str(start[0]),str(split)],
            'terminal_boxes_by_depth': dict(sorted(leaves.items())),
            'rim_survivors_up_to_symmetry': 0}
