"""Exact choices for adjoining one whole face across an exposed edge.

An oriented edge a->b is traversed in the known facet. A candidate new
facet therefore starts at b, continues to a, and has a prescribed outward
normal and oriented unit directions. No side length is selected.
"""
from functools import cache

from parquet_layer_links import fold_cosine, outer_link
from parquet_octagon_rim import finite_menu
from parquet_rim8_frames import edge_directions, neg, neighbor_normal, vector_id
from parquet_sixty_acute_rims import CATALOGUE


@cache
def vector(key):
    """Recover a FLINT unit vector from its three exact scalar identifiers."""
    return tuple(map(fold_cosine, key))


@cache
def _endpoint(fan, start):
    menu = finite_menu(fan)
    if menu is None:
        return None
    # At a outgoing, at b incoming. Keep the new sector with its own fold.
    return frozenset((b,y) if start else (a,x) for a,x,b,y,_ in menu)


@cache
def _enlarged_link(fan, label, fold, start):
    labels = fan.labels + (label,) if start else (label,) + fan.labels
    folds = fan.folds + (fold,) if start else (fold,) + fan.folds
    return outer_link(labels, tuple(map(fold_cosine, folds)))


@cache
def _frame(old_normal, direction, fold):
    first = neg(vector(direction))
    normal = neighbor_normal(vector(old_normal), first, fold_cosine(fold))
    return vector_id(normal), vector_id(first)


@cache
def _directions(normal, first, word):
    return tuple(map(vector_id,edge_directions((vector(normal),vector(first)),word)))


@cache
def face_options(start_fan, end_fan, old_normal, direction):
    """Candidates (normal ID, rooted word, direction IDs), or an undetermined fold.

    Fans are RimVertex objects in boundary_chains order. Spatial arguments
    are vector_id triples. In particular, () proves the edge impossible;
    None leaves its fold to other edges or a later geometric equation.
    If a vertex is already known through several disjoint fans, only the fan
    ending on this edge is needed; dropping the other known sectors merely
    relaxes the test. The finite endpoint budget allows at most two missing
    sectors. A single sector's label is recovered from the exact ray gap.
    """
    at_a = _endpoint(start_fan,True)
    at_b = _endpoint(end_fan,False)
    if at_a is None and at_b is None:
        return None
    choices = []
    if at_b is not None:
        candidates = ((fold,w) for label,fold in at_b for w in CATALOGUE.corner_words(label))
    else:
        candidates = ((fold,w[-1:]+w[:-1]) for label,fold in at_a for w in CATALOGUE.corner_words(label))
    for fold,word in candidates:
        if at_a is None and not _enlarged_link(start_fan,word[1],fold,True):
            continue
        if at_b is None and not _enlarged_link(end_fan,word[0],fold,False):
            continue
        if at_a is not None and (word[1],fold) not in at_a:
            continue
        normal,first = _frame(old_normal,direction,fold)
        choices.append((normal,word,_directions(normal,first,word)))
    return tuple(sorted(choices))
