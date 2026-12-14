"""Test all full face words along the four free vertices of an octagon arc.

Three new faces meet the internal edges and each quadrivalent vertex has
one more face. Work only on their common exposed chain. An obstruction on
that chain persists under all choices beyond the two ends and further gluings.
"""

import json
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path

from flint import ctx

from parquet_layer_belts import _fold, _quad_spokes
from parquet_layer_links import angle, dot, fold_cosine, fold_id, known_rays, outer_link
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_octagon_rim import RimVertex, completions, finite_menu
from parquet_sixty_acute_rims import CATALOGUE


ROOT = Path(__file__).resolve().parents[1]


@cache
def spoke_pairs(path, n=8):
    """Fold cosines on the first and last new spoke at each free panel vertex."""
    incoming = (n, (n, 3), ())
    result = []
    for state in path:
        if len(state) == 3:
            incoming_label, anchor, walked = incoming
            outgoing = (incoming_label, anchor, walked + ((n, state),))
            left, right = _quad_spokes(n, state, incoming, outgoing, True)
        else:
            assert len(state) == 2
            outgoing = (n, state, ())
            assert _fold(incoming, True) == tri_cos(n, *state, True)
            left = right = tri_cos(*state, n, True)
        result.append((fold_id(left), fold_id(right)))
        incoming = outgoing
    assert _fold(incoming, True) == _fold((n, (n, 3), ()), True)
    return result


def exposed_chain(edge_words, corner_words, spokes):
    """Boundary vertices between the two outermost corner-face spokes.

    A corner word starts at its octagon vertex and proceeds along the incoming
    spoke. An edge word starts at the earlier of its two octagon vertices.
    A triangular edge face identifies the two spoke tips on its outer arc.
    """
    slots = []
    for i, corner in enumerate(corner_words):
        if corner:
            slots.append((corner[1:], spokes[i][0]))
        if i < len(edge_words):
            slots.append((edge_words[i][:1:-1], spokes[i][1]))
    return exposed_slot_chain(slots)


def exposed_slot_chain(slots):
    """Read full interior fans of an open sequence of exterior face arcs."""
    open_arcs = [i for i, (arc, _) in enumerate(slots) if len(arc) > 1]
    # Boundary vertices beyond these two ends can acquire incident sectors
    # at the next tip of the octagon. Use only complete intervening chains.
    if not open_arcs:
        return []
    vertices = []
    for left, right in zip(open_arcs, open_arcs[1:]):
        arc = slots[left][0]
        vertices.extend(RimVertex((a,), ()) for a in arc[1:-1])
        labels = (arc[-1],) + tuple(slots[i][0][0] for i in range(left+1, right+1))
        folds = tuple(slots[i][1] for i in range(left+1, right+1))
        vertices.append(RimVertex(labels, folds))
    vertices.extend(RimVertex((a,), ()) for a in slots[open_arcs[-1]][0][1:-1])
    return vertices


@cache
def closed_fan(vertex):
    rays = known_rays(vertex.labels, vertex.folds)
    return dot(rays[0], rays[-1]) == 1


@cache
def has_link(vertex):
    return outer_link(vertex.labels, tuple(fold_cosine(i) for i in vertex.folds))


def compatible(left_menu, right_menu):
    return any(x == y and CATALOGUE.admits_edge(a, b)
               for _, _, a, x, _ in left_menu for b, y, _, _, _ in right_menu)


def entering_fails(left_menu, right):
    """Does every outgoing choice rule out the link at the next vertex?"""
    for _, _, other_end_label, incoming_fold, _ in left_menu:
        for first_label in CATALOGUE.neighbors(other_end_label):
            labels = (first_label,) + right.labels
            used = sum(map(angle, labels))
            if used < 1:
                return False  # A third missing sector or a free fold is possible.
            if used < 2 and completions(labels, (incoming_fold,) + right.folds):
                return False
    return True


def word_domains(path):
    edge_domains = [CATALOGUE.edge_words(left[-1], right[0])
                    for left, right in zip(path, path[1:])]
    corner_domains = [CATALOGUE.corner_words(state[1]) if len(state) == 3 else ((),)
                      for state in path]
    return edge_domains, corner_domains


@cache
def assignment_obstruction(path, edges, corners):
    """Return (failed stage, evidence) or None for an unobstructed strip.

    The three edge words and four corner words are rooted as in exposed_chain.
    Arguments are tuples. At a trivalent vertex supply the empty corner word.
    This local test leaves both ends of the strip free.
    """
    edge_domains, corner_domains = word_domains(path)
    assert len(edges) == 3 and len(corners) == 4
    assert all(w in opts for w, opts in zip(edges + corners, edge_domains + corner_domains))
    vertices = exposed_chain(edges, corners, spoke_pairs(path))
    if any(not has_link(v) for v in vertices):
        return "outer_link", {}
    # A closed trihedral fan can occur on the all-trivalent arc. Its exposed
    # end rays have already joined. Treat both seam adjacencies as undetermined
    # here, since this strip certifies exclusions without assembling the seam.
    menus = [None if closed_fan(v) else finite_menu(v) for v in vertices]
    if any(a is not None and b is not None and not compatible(a, b)
           for a, b in zip(menus, menus[1:])):
        return "neighboring_folds", {}
    for i, (left, right) in enumerate(zip(menus, vertices[1:])):
        if left is None or closed_fan(right) or not entering_fails(left, right):
            continue
        return "entered_link", {
            "edge_faces_along_octagon": edges, "corner_faces": corners,
            "exposed_sectors": [v.labels for v in vertices],
            "forced_at": vertices[i].labels, "fails_at": right.labels,
            "outgoing_choices": [
                {"corner_label": a, "cosine": repr(fold_cosine(f)),
                 "checked_next_labels": sorted(CATALOGUE.neighbors(a))}
                for a, f in sorted({(s[2], s[3]) for s in left})
            ],
        }
    return None


def certificate(path):
    """Test every full-face assignment, independently of lengths and the other arcs."""
    edge_domains, corner_domains = word_domains(path)
    stages = Counter()
    propagated_failures = []
    for edges in product(*edge_domains):
        for corners in product(*corner_domains):
            stages["assignments"] += 1
            rejection = assignment_obstruction(path, edges, corners)
            if rejection and rejection[0] == "outer_link":
                continue
            stages["all_outer_links"] += 1
            if rejection and rejection[0] == "neighboring_folds":
                continue
            stages["neighboring_finite_menus"] += 1
            if rejection:
                assert rejection[0] == "entered_link"
                propagated_failures.append(rejection[1])
            else:
                stages["survive"] += 1
    return {"counts": {k: stages[k] for k in
                       ("assignments", "all_outer_links", "neighboring_finite_menus", "survive")},
            "edge_domain_sizes": list(map(len, edge_domains)),
            "corner_domain_sizes": list(map(len, corner_domains)),
            "propagated_failures": propagated_failures}


def checks_by_arc(paths):
    with ctx.workprec(192):
        return {i+1: certificate(path) for i, path in enumerate(paths)}


def critical_gaps(paths):
    """Exact comparisons that certify the last obstruction on each blocked arc."""
    root_two = REAL(2).sqrt()
    def gap(labels, folds, expected, lower, upper):
        rays = known_rays(labels, folds)
        value = dot(rays[0], rays[-1])
        assert value == expected
        assert REAL.lt(trig(upper, True)[0], value) and REAL.lt(value, trig(lower, True)[0])
        return {"known_sectors": labels, "gap_cosine": repr(value),
                "angle_strictly_between_labels": (lower, upper)}

    # On arc 2 the two corner faces adjacent to the middle edge face are
    # rectangles. At a trapezoid use the first of its two far vertices.
    spokes = spoke_pairs(paths[1])
    before, after = spokes[1][1], spokes[2][0]
    triangle = gap((4, 3, 4), (before, after), (1-2*root_two)/4, 5, 6)
    trapezoid = gap((4, 6), (before,), -(2+root_two)/4, 11, 12)

    # On arc 1 the only assignment surviving the neighboring fold comparisons
    # has T,rectangle,T across its three consecutive edges.
    t, r = (3,)*3, (4,)*4
    chain = exposed_chain((t, r, t), (r, t, t, r), spoke_pairs(paths[0]))
    v, w = chain[1:3]
    assert (v.labels, w.labels) == ((4, 3, 3), (3, 4))
    state, = finite_menu(v)
    first, fold = state[2:4]
    assert first == 3 and fold_cosine(fold) == -2*root_two/3
    assert CATALOGUE.neighbors(first) == {3, 6}
    folds = (fold,) + w.folds
    entered_3 = gap((3,) + w.labels, folds, -(2+3*root_two)/8, 9, 10)
    entered_6 = gap((6,) + w.labels, folds, (2-root_two)/8, 3, 4)
    return {"arc_1_forced_outgoing_fold": repr(fold_cosine(fold)),
            "arc_1_entered": [entered_3, entered_6], "arc_2_middle": [triangle, trapezoid]}


def census():
    data = json.loads((ROOT / "output/parquet-sixty-six-belts.json").read_text())
    octagon, = (r for r in data["closures_by_panel_size"] if r["n"] == 8)
    paths = [tuple(map(tuple, arc)) for arc in octagon["oriented_free_arc_words"]]
    # Both arc interiors are independent of which first-layer octagon carries
    # the arc. The fold at the starting tip is the same at both kinds of tip.
    checks = checks_by_arc(paths)
    obstructed = {i: c for i, c in checks.items() if c["counts"]["survive"] == 0}
    assert tuple(obstructed) == (1, 2)
    assert list(obstructed[1]["counts"].values()) == [100, 4, 1, 0]
    assert list(obstructed[2]["counts"].values()) == [8, 0, 0, 0]
    bridges = json.loads((ROOT / "output/parquet-rim8-incidence.json").read_text())
    controls = json.loads((ROOT / "output/parquet-rim8-cupola.json").read_text())
    passing = {tuple(i+1 for i in r) for r in bridges["surviving_path_triples"]}
    realized = set(map(tuple, controls["augmented_family"]["realized_rim_indices"]))
    unresolved = sorted(passing - realized)
    assert not any(set(r).intersection(obstructed) for r in realized)
    rim_obstructions = [{"rim": r, "obstructing_arcs": sorted(set(r).intersection(obstructed))}
                        for r in unresolved]
    assert len(rim_obstructions) == 20 and all(r["obstructing_arcs"] for r in rim_obstructions)
    return {"arc_indices": "one-based octagon arc indices",
            "stages": "all word assignments, all individual outer links possible, neighboring finite fold menus match, entered links possible",
            "scope": "a rejection is universal on this arc; passing is necessary for a continuation",
            "arc_checks": checks, "critical_gaps": critical_gaps(paths),
            "rim_obstructions": rim_obstructions, "continuable_boundaries": []}


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
