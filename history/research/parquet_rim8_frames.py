"""Exact outward frames of the facets prescribed by a side-panel rim.

Each frame consists of an outward unit normal and the first oriented unit
edge. Occurrences use the order and orientations of parquet_rim8_lengths.patch.
Core coordinates fix an orthogonal frame only: each subsequent direction
comes from a prescribed angle and fold and is independent of lengths.
"""
from functools import cache

from parquet_f_cap_witnesses import sub
from parquet_layer_belts import _fold
from parquet_layer_links import cross, dot, fold_id
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_sixty_ncap_witnesses import truncated_model


def neg(a):
    return tuple(-x for x in a)


def combination(a, u, b, v):
    return tuple(a*x + b*y for x,y in zip(u,v))


def unit(v):
    length = dot(v,v).sqrt()
    return tuple(x/length for x in v)


def vector_id(v):
    """An exact, hashable key using algebraic scalar interning."""
    return tuple(fold_id(x) for x in v)


def edge_directions(frame, word):
    """Rotate the first edge through the exterior angles in positive order."""
    normal, first = frame
    directions = [first]
    for label in word[1:]+word[:1]:
        c,s = trig(label, True)
        d = directions[-1]
        directions.append(combination(-c, d, s, cross(normal,d)))
    assert directions.pop() == first
    return tuple(directions)


def intrinsic_core(panel_size):
    """Fix only a Cartesian frame for B. Its trivalent links force its five folds."""
    seed = (3,6,6,6,6)
    zero, one = REAL(0), REAL(1)
    frame = ((zero,zero,one),(one,zero,zero))
    seed_directions = edge_directions(frame, seed)
    sizes = (panel_size,4,panel_size,4,panel_size)
    frames, directions = [frame], []
    # Traverse each shared edge opposite to the positive boundary of B.
    for i, size in enumerate(sizes):
        direction = neg(seed_directions[4-i])
        fold = tri_cos(seed[-i], size, sizes[i-1], True)
        assert fold == tri_cos(seed[-i-1], size, sizes[(i+1)%5], True)
        normal = neighbor_normal(frame[0], direction, fold)
        frames.append((normal, direction))
        directions.append(edge_directions(frames[-1],(size,)*size))
    return tuple(frames), tuple(directions)


@cache
def core(panel_size=8):
    if panel_size != 8:
        return intrinsic_core(panel_size)
    points, faces = truncated_model(8)
    outward = []
    for ring, labels in faces:
        a,b,c = (points[v] for v in ring[:3])
        normal = unit(cross(sub(b,a),sub(c,a)))
        if REAL.lt(dot(normal,a),0):
            ring,labels,normal = ring[::-1],labels[::-1],neg(normal)
        outward.append((ring,labels,normal))
    (seed,labels,normal), = (item for item in outward if len(item[0]) == 5)
    k = labels.index(3)
    seed = seed[k:] + seed[:k]
    frames = [(normal, unit(sub(points[seed[1]],points[seed[0]])))]
    corners = [seed[0], *reversed(seed[1:])]
    panels = []
    for a,b in zip(corners,corners[1:]+corners[:1]):
        (ring,_,n), = (item for item in outward if
                       any(x == a and y == b for x,y in zip(item[0],item[0][1:]+item[0][:1])))
        k = ring.index(a)
        ring = ring[k:] + ring[:k]
        panels.append(tuple(unit(sub(points[y],points[x]))
                            for x,y in zip(ring,ring[1:]+ring[:1])))
        frames.append((n,panels[-1][0]))
    assert tuple(map(len,panels)) == (8,4,8,4,8)
    return tuple(frames),tuple(panels)


def neighbor_normal(n, d, cosine):
    # d follows the rim in the direction of the exterior face,
    # opposite to the octagon's positively oriented boundary edge.
    return combination(-cosine,n,(1-cosine*cosine).sqrt(),cross(n,d))


@cache
def arc_frames(panel, path, panel_size=8):
    frames, directions = core(panel_size)
    n, _ = frames[panel+1]
    ring = directions[panel]
    key = (panel_size,(panel_size,3),())
    following, corners = [], []
    for i, state in enumerate(path):
        incoming, outgoing = neg(ring[panel_size-2-i]), neg(ring[panel_size-3-i])
        old = _fold(key,True)
        key = ((panel_size,state,()) if len(state)==2
               else (panel_size,key[1],key[2]+((panel_size,state),)))
        new = _fold(key,True)
        left,right = neighbor_normal(n,incoming,old), neighbor_normal(n,outgoing,new)
        if following:
            assert following[-1][0] == left
        following.append((right,outgoing))
        ca,sa = trig(state[0],True)
        cb,sb = trig(state[-1],True)
        before = combination(-ca,incoming,sa,cross(left,incoming))
        after = combination(cb,outgoing,sb,cross(right,outgoing))
        if len(state)==3:
            assert dot(before,after) == trig(state[1],True)[0]
            corners.append((unit(cross(after,before)),after))
        else:
            assert before == after
    return tuple(following),tuple(corners)


@cache
def face_frames(arcs, panel_size=8):
    core_frames, _ = core(panel_size)
    intervals, corners = [], []
    for panel,path in zip((0,2,4),arcs):
        outgoing, middle = arc_frames(panel,path,panel_size)
        intervals.extend(outgoing)
        corners.extend(middle)
    return (*core_frames, *intervals, *corners)
