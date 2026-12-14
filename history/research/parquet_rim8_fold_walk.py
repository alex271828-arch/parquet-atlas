"""Match exact rim folds between finite convex-link menus on an open disk."""
from functools import cache
from itertools import product

from parquet_layer_links import angle, convex, dot, known_rays
from parquet_mixed_chains import trig
from parquet_octagon_rim import RimVertex, completions, finite_menu, link_fold
from parquet_sixty_acute_rims import CATALOGUE


def _reverse_vertex(vertex):
    return RimVertex(vertex.labels[::-1], vertex.folds[::-1])


def _reverse_choice(choice):
    a, x, b, y, same = choice
    return b, y, a, x, same


def _meet(first, second):
    return first[3] == second[1] and CATALOGUE.admits_edge(first[2], second[0])


@cache
def _entered(vertex, previous, fold):
    """Return None when the incoming data leave a possibly continuous link."""
    options = set()
    for a in CATALOGUE.neighbors(previous):
        labels = (a,) + vertex.labels
        used = sum(map(angle, labels))
        if used < 1:
            return None
        if used >= 2:
            continue
        for rays, full in completions(labels, (fold,) + vertex.folds):
            same = len(full) == len(labels)
            j = 0 if same else len(labels)
            options.add((a, fold, full[j], link_fold(rays, full, j), same))
    return sorted(options)


@cache
def exterior_sectors(vertex, choice):
    """All complementary sequences, starting at the outgoing rim edge.

    The empty sequence records a closed fan at which two exposed edges must
    be identified. A single sector meets both the incoming and outgoing edges.
    """
    a, x, b, y, same = choice
    known = vertex.labels
    if sum(map(angle, known)) >= 1:
        answers = set()
        k = len(known)
        for rays, full in completions(known, vertex.folds):
            if len(full) == k:
                z = link_fold(rays, full, 0)
                candidate = (known[-1], z, known[0], z, False)
            else:
                candidate = (full[-1], link_fold(rays, full, 0),
                             full[k], link_fold(rays, full, k), len(full) == k+1)
            if candidate == choice:
                answers.add(full[k:])
        return tuple(sorted(answers))

    if same:
        if a != b or sum(map(angle, known)) + angle(a) >= 2:
            return ()
        # A common exterior face joins the two boundary rays directly.
        rays = known_rays(known, vertex.folds)
        if dot(rays[0], rays[-1]) != trig(a, True)[0] or not convex(rays):
            return ()
        full = known + (a,)
        if link_fold(rays, full, 0) != x or link_fold(rays, full, len(known)) != y:
            return ()
        return ((a,),)
    # The incoming and outgoing neighboring faces fix both end rays.
    # The augmented chain uses at least 3 * 60 degrees, so all remaining
    # possibilities have a finite exact menu.
    labels = (a,) + known + (b,)
    if sum(map(angle, labels)) >= 2:
        return ()
    return tuple(sorted({(b,) + full[len(labels):] + (a,)
                         for _, full in completions(labels, (x,) + vertex.folds + (y,))}))


def _connect(vertices, left, right):
    if not vertices:
        return [()] if _meet(left, right) else []
    forward = _entered(vertices[0], left[2], left[3])
    if forward is not None:
        return [(choice,) + tail for choice in forward
                for tail in _connect(vertices[1:], choice, right)]
    reverse = _entered(_reverse_vertex(vertices[-1]), right[0], right[1])
    if reverse is not None:
        return [head + (choice,) for choice in map(_reverse_choice, reverse)
                for head in _connect(vertices[:-1], left, choice)]
    if len(vertices) != 1:
        raise ValueError("This chain has adjacent vertices with undetermined rim folds")
    return [(choice,) for a, b, same in product(CATALOGUE.neighbors(left[2]),
                                                CATALOGUE.neighbors(right[0]), (True, False))
            for choice in [(a, left[3], b, right[1], same)]
            if exterior_sectors(vertices[0], choice)]


def face_intervals(path):
    """Maximal runs assigned to one exterior face, in boundary order."""
    breaks = [i for i, choice in enumerate(path) if not choice[-1]]
    if not breaks:
        return [(0, tuple(s[0] for s in path))]
    runs = []
    for i in breaks:
        labels = [path[i][2]]
        j = (i+1) % len(path)
        while path[j][-1]:
            labels.append(path[j][0])
            j = (j+1) % len(path)
        labels.append(path[j][0])
        runs.append((i, tuple(labels)))
    return runs


def full_words_possible(path):
    if all(choice[-1] for choice in path):
        labels = tuple(s[0] for s in path)
        return labels in CATALOGUE.corner_words(labels[0])
    return all(any(w[:len(labels)] == labels for w in CATALOGUE.corner_words(labels[0]))
               for _, labels in face_intervals(path))


def matching_cycles(vertices, *, relax_anchor_labels=False):
    """Enumerate local sector/fold choices in the supplied cyclic orientation.

    An entry (a,x,b,y,same) gives both exterior corner labels, both fold
    IDs and whether the exterior facet continues along the boundary. Fold
    IDs use the project's exact algebraic interning; use fold_cosine for
    serialization. Multiple corner-only faces with the same edge data are
    available via exterior_sectors. Setting relax_anchor_labels drops the
    endpoint word test only on edges between consecutive finite vertices.
    A returned cycle then witnesses agreement of dihedral cosines alone.
    """
    vertices = tuple(vertices)
    anchors = [i for i, v in enumerate(vertices) if finite_menu(v) is not None]
    if not anchors:
        raise ValueError("At least one rim vertex must have a finite fold menu")
    first = anchors[0]
    ring = vertices[first:] + vertices[:first]
    indices = [i-first for i in anchors] + [len(ring)]
    for states in product(*(finite_menu(vertices[i]) for i in anchors)):
        gaps = []
        for j, (a,b) in enumerate(zip(indices,indices[1:])):
            here = states[j]
            following = states[(j+1)%len(states)]
            if relax_anchor_labels and b == a+1:
                options = [(here,)] if here[3] == following[1] else []
            else:
                options = [(here,) + path for path in _connect(ring[a+1:b], here, following)]
            if not options:
                break
            gaps.append(options)
        else:
            for choices in product(*gaps):
                path = sum(choices, ())
                yield path[-first:] + path[:-first] if first else path
