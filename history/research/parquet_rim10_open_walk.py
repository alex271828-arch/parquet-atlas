"""Exact fold and catalogue-word propagation on a free-ended exposed strip."""
from functools import cache
from itertools import product

from parquet_layer_links import angle, convex, dot, extra_rays, fold_cosine, fold_id, known_rays
from parquet_mixed_chains import REAL, trig
from parquet_octagon_rim import RimVertex, finite_menu, link_fold
from parquet_rim8_fold_walk import _entered, _meet, _reverse_choice, _reverse_vertex, exterior_sectors
from parquet_rim8_layer_links import CATALOGUE, has_link


@cache
def _seam(vertex):
    rays = known_rays(vertex.labels, vertex.folds)
    if dot(rays[0], rays[-1]) != 1:
        return None
    return link_fold(rays[:-1], vertex.labels, 0)


def _join_seams(vertices):
    """A closed fan glues its two bounding edges, hence their far endpoints."""
    chain = list(vertices)
    joins = 0
    while True:
        if any(not has_link(v) for v in chain):
            return None, joins
        i = next((j for j in range(1,len(chain)-1) if _seam(chain[j]) is not None), None)
        if i is None:
            return tuple(chain), joins
        left, middle, right = chain[i-1:i+2]
        joined = RimVertex(left.labels + right.labels, left.folds + (_seam(middle),) + right.folds)
        chain[i-1:i+2] = [joined]
        joins += 1


@cache
def _gap(vertices, left, right):
    """Match a chain between any prescribed end states. None leaves an end free.

    A run whose two end folds still fail to determine links is kept as
    unknown positions. Such a row cannot certify local existence by itself.
    """
    if not vertices:
        if left is None or right is None or _meet(left, right):
            return ((),)
        return ()
    if left is not None:
        options = _entered(vertices[0], left[2], left[3])
        if options is not None:
            return tuple((s,)+tail for s in options for tail in _gap(vertices[1:], s, right))
    if right is not None:
        options = _entered(_reverse_vertex(vertices[-1]), right[0], right[1])
        if options is not None:
            return tuple(head+(s,) for s in map(_reverse_choice, options)
                         for head in _gap(vertices[:-1], left, s))
    if left is not None and right is not None and len(vertices) == 1:
        return tuple((s,) for a,b,same in product(CATALOGUE.neighbors(left[2]),
                                                  CATALOGUE.neighbors(right[0]), (True, False))
                     for s in [(a,left[3],b,right[1],same)] if exterior_sectors(vertices[0],s))
    return ((None,)*len(vertices),)


@cache
def _word_exists(segment):
    # The first and last vertices of a run can be identified on a completion.
    # Permit a run to return to its initial corner of the exterior face.
    return any(all(word[i % len(word)] == k for i,k in enumerate(segment))
               for word in CATALOGUE.corner_words(segment[0]))


def _face_words(path):
    run = []
    for s in path:
        if s is None:
            if run and not _word_exists(tuple(run)):
                return False
            run = []
            continue
        run.append(s[0])
        if not s[-1]:
            if not _word_exists(tuple(run)):
                return False
            run = [s[2]]
    return not run or _word_exists(tuple(run))


def _alternating_fans(chain):
    return (len(chain) in (2,4) and chain[0].labels in ((4,3),(3,4))
            and chain == (chain[0],_reverse_vertex(chain[0]))*(len(chain)//2))


@cache
def _short_completions(v):
    """One- or two-sector completions of the known (4,3) fan or its reverse."""
    rays = known_rays(v.labels, v.folds)
    gap = dot(rays[0],rays[-1])
    n, = (n for n in (8,10) if gap == trig(n,True)[0])
    assert convex(rays)
    labels = v.labels + (n,)
    states = [(n,link_fold(rays,labels,0),n,link_fold(rays,labels,2),True)]
    # Defect is strict; the missing budget is 210 degrees. A second
    # angle is at least 60 degrees, hence each of two labels is <= 11.
    for a,b in product(range(3,12), repeat=2):
        if sum(map(angle,v.labels+(b,a))) >= 2:
            continue
        ray = extra_rays(rays,gap,b,a)
        if ray is not None and convex(rays+[ray]):
            full = v.labels + (b,a)
            states.append((a,link_fold(rays+[ray],full,0),b,link_fold(rays+[ray],full,2),False))
    return tuple(states)


@cache
def _three_sectors(v, incoming_fold):
    """A unique three-sector completion for this entry fold, when it exists."""
    if not REAL.lt(abs(fold_cosine(incoming_fold)), 1):
        return None
    # The only three possible sectors below 210 degrees are (3,3,3).
    # Append the incoming sector to the known fan and solve for the point
    # splitting the remaining gap into two arcs of length 60 degrees.
    labels = (3,)+v.labels
    rays = known_rays(labels,(incoming_fold,)+v.folds)
    gap = dot(rays[0],rays[-1])
    if not REAL.lt(abs(gap),1) or not convex(rays):
        return None
    extra = extra_rays(rays,gap,3,3)
    if extra is None or not convex(rays+[extra]):
        return None
    return 3, incoming_fold, 3, link_fold(rays+[extra],labels+(3,3),len(labels)), False


def _sample_between(lower, upper):
    denominator = 2
    while True:
        for i in range(1-denominator, denominator, 2):
            q = REAL(i)/denominator
            if REAL.lt(lower,q) and REAL.lt(q,upper):
                return q
        denominator *= 2


@cache
def _parameter_limits(v):
    """Bounds of the five-sector link family, from its flat-corner limits.

    At an internal endpoint of a feasible interval the limiting convex
    spherical pentagon has one straight corner. Its positive sides have
    perimeter 330 degrees, and the two known sectors have a strict turn,
    so a supporting great circle cannot contain the entire polygon. The
    turn separating the known sectors is fixed, and flattening at the
    entry would require x = -1. Merging the last known side with the
    following 60-degree side gives a gap too long for the last two sides.
    This leaves the two mergers of consecutive unknown 60-degree sides.
    """
    extended = (v.labels[0], {3:6, 4:12}[v.labels[1]])
    rays = known_rays(extended,v.folds)
    assert REAL.lt(dot(rays[0],rays[-1]),trig(6,True)[0])
    first, = (fold_cosine(x) for a,x,b,_,_ in _short_completions(v) if (a,b) == (3,6))
    last, = (fold_cosine(x) for a,x,b,_,_ in _short_completions(v) if (a,b) == (6,3))
    assert REAL.lt(-1,first) and REAL.lt(first,last) and REAL.lt(last,1)
    for x,allowed in ((_sample_between(-1,first),False), (_sample_between(first,last),True),
                      (_sample_between(last,1),False),
                      (first,False), (last,False)):
        assert bool(_three_sectors(v,fold_id(x))) == allowed
    return first, last


@cache
def _alternating_tail(vertices, previous):
    if not vertices:
        return ((),)
    v = vertices[0]
    states = [s for s in _short_completions(v) if _meet(previous,s)]
    if CATALOGUE.admits_edge(previous[2], 3):
        state = _three_sectors(v, previous[3])
        if state:
            states.append(state)
    return tuple((s,)+tail for s in states for tail in _alternating_tail(vertices[1:],s))


def _anchored_alternating(chain):
    # Every solution with a short completion has a finite anchor somewhere.
    # If all four have three sectors, a single incoming cosine determines
    # every remaining fold. Reflection of the preceding link supplies the
    # unique solution at the next reversed fan, so the end cosines coincide.
    paths = set()
    for i,v in enumerate(chain):
        before = tuple(_reverse_vertex(w) for w in reversed(chain[:i]))
        for s in _short_completions(v):
            for head,tail in product(_alternating_tail(before,_reverse_choice(s)),
                                     _alternating_tail(chain[i+1:],s)):
                path = tuple(_reverse_choice(t) for t in reversed(head))+(s,)+tail
                if _face_words(path):
                    paths.add(path)
    lo, hi = _parameter_limits(chain[0])
    sample_fold = _sample_between(lo,hi)
    sample = _three_sectors(chain[0], fold_id(sample_fold))
    assert sample and _three_sectors(chain[1],sample[3]) == _reverse_choice(sample)
    return tuple(sorted(paths))


@cache
def _open_paths(chain):
    """Check all finite anchors simultaneously, with no choice of outside folds."""
    anchors = [i for i,v in enumerate(chain) if finite_menu(v) is not None]
    if not anchors:
        if _alternating_fans(chain):
            return _anchored_alternating(chain) + ((None,)*len(chain),)
        return ((None,)*len(chain),)
    result = set()
    for states in product(*(finite_menu(chain[i]) for i in anchors)):
        segments = []
        left, begin = None, 0
        for i,right in zip(anchors,states):
            paths = _gap(chain[begin:i], left, right)
            if not paths:
                break
            segments.append(tuple(p + (right,) for p in paths))
            begin, left = i+1, right
        else:
            segments.append(_gap(chain[begin:], left, None))
            for parts in product(*segments):
                path = sum(parts, ())
                if _face_words(path):
                    result.add(path)
    return tuple(sorted(result,key=lambda p:tuple(s or () for s in p)))


def _contact(state, incoming):
    if state is None:
        return None
    label,fold = state[:2] if incoming else state[2:4]
    return (label, fold)


@cache
def open_contacts(vertices):
    """Correlated end ports as (sector label, exact interned cosine), or None."""
    chain, _ = _join_seams(vertices)
    paths = _open_paths(chain) if chain is not None else ()
    return frozenset((_contact(p[0],True), _contact(p[-1],False)) if p else (None,None) for p in paths)


@cache
def ports_permit(vertices, incoming, outgoing):
    """Exact membership for specified non-null (corner label, fold ID) ports."""
    contacts = open_contacts(vertices)
    if (incoming,outgoing) in contacts:
        return True
    if (None,None) not in contacts:
        return False
    chain, _ = _join_seams(vertices)
    if not _alternating_fans(chain):
        raise ValueError("This symbolic chain has no specialized port relation")
    lo, hi = _parameter_limits(chain[0])
    x = fold_cosine(incoming[1])
    return incoming == outgoing and incoming[0] == 3 and REAL.lt(lo,x) and REAL.lt(x,hi)


@cache
def open_walk(vertices):
    """Return local walk status and paired terminal labels and fold cosines.

    Contacts refer to the two edges connecting the exposed interior chain to
    its omitted end fans. A null contact pair represents the parametric family
    when one is recorded. Complete means every port pair has a decision
    predicate, including the strict interval in that family. Distinct angular
    walks may share contacts.
    """
    chain, joins = _join_seams(vertices)
    paths = _open_paths(chain) if chain is not None else ()
    relations = [tuple((s[0], repr(fold_cosine(s[1]))) if s else None for s in pair)
                 for pair in open_contacts(vertices)]
    finite_only = all(None not in p for p in paths)
    parametric = bool(chain and _alternating_fans(chain))
    return {'survives':bool(paths), 'complete':finite_only or parametric, 'finite_only':finite_only,
            'parametric_family': ({'terminal_labels': (3,3), 'same_terminal_cosine':True,
                                   'strict_cosine_interval':list(map(repr,_parameter_limits(chain[0]))),
                                   'complement_sectors_at_each_vertex':(3,3,3)}
                                  if parametric else None),
            'seam_joins':joins, 'finite_walks':sum(None not in p for p in paths),
            'partly_determined_walks':sum(None in p for p in paths),
            'end_contacts':sorted(relations,key=repr)}
