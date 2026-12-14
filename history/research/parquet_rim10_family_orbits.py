"""Count dodecahedral edge-bevel families with cupolas and collapsed decagons."""
from collections import Counter
from itertools import combinations, product
import json

import networkx as nx
import numpy as np

from parquet_sixty_ncap_edge_orbits import edge_orbits, ineligible_count, ineligible_identity
from parquet_sixty_ncap_witnesses import platonic


def _face_actions(graph, faces):
    ids = {frozenset(face):i for i,face in enumerate(faces)}
    actions = []
    for g in nx.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter():
        face_action = tuple(ids[frozenset(g[v] for v in face)] for face in faces)
        actions.append((g, face_action))
    assert len(actions) == 120
    return actions


def _image(indices, action):
    return tuple(sorted(action[i] for i in indices))


def _bits_with_mark(incident, cycles):
    """Invariant bevel assignments with a prescribed selected-degree-two vertex."""
    orbits = sorted(set(incident))
    valid = sum(sum(bits[orbits.index(i)] for i in incident) == 2
                for bits in product((0,1), repeat=len(orbits)))
    return valid * 2**(cycles-len(orbits))


def _brute_fixed(incidences, cycles):
    """Direct bitmask control on all small quotient graphs, including identities."""
    masks = np.arange(2**cycles, dtype=np.int64)
    witnessed = np.zeros_like(masks, dtype=bool)
    for inc in incidences:
        witnessed |= sum((masks >> i) & 1 for i in inc) == 2
    return int(np.count_nonzero(witnessed))


def _subsets(indices):
    for size in range(len(indices)+1):
        yield from combinations(indices, size)


def _subset_orbits(indices, group):
    """Subsets modulo a group of (vertex action, face action) pairs."""
    seen = set()
    for subset in _subsets(indices):
        if subset in seen:
            continue
        orbit = {_image(subset,a) for _,a in group}
        seen.update(orbit)
        stabilizer = [(g,a) for g,a in group if _image(subset,a) == subset]
        assert len(orbit)*len(stabilizer) == len(group)
        yield subset, len(orbit), stabilizer


def _edge_fixed_counts(free, witnesses, stabilizer, identity_control):
    """Fixed subsets with an admissible decagonal B, unmarked and marked."""
    fixed = {}
    for g, face_action in stabilizer:
        all_inc = edge_orbits(free,g)
        cycles = len({i for inc in all_inc for i in inc})
        inc = [e for v,e in zip(free,all_inc) if v in witnesses]
        assert all(len(e) == 3 for e in inc)
        relevant = len({i for e in inc for i in e})
        bad = ineligible_count(inc) * 2**(cycles-relevant)
        good = 2**cycles-bad
        if identity_control is not None and cycles == free.number_of_edges():
            assert bad == identity_control
        if cycles <= 15:
            assert good == _brute_fixed(inc,cycles)
        marked = sum(_bits_with_mark(e,cycles) for v,e in zip(free,all_inc)
                     if g[v] == v and v in witnesses)
        fixed[face_action] = (cycles,good,marked)
    return fixed


def _enumerate(allow_collapse):
    _, adjacency, faces = platonic(10)
    graph = nx.Graph(adjacency)
    faces = tuple(map(tuple, faces))
    dual = nx.Graph()
    dual.add_nodes_from(range(len(faces)))
    dual.add_edges_from((a,b) for a,b in combinations(range(len(faces)),2)
                        if set(faces[a]) & set(faces[b]))
    assert dual.number_of_edges() == 30
    actions = _face_actions(graph, faces)
    perimeters = [set(tuple(sorted((v,w))) for v,w in zip(f,f[1:]+f[:1])) for f in faces]
    shallow, collapsed = [], []
    grouped, marked, seat_sizes = Counter(), Counter(), Counter()
    for seats, seat_size, seat_group in _subset_orbits(range(12),actions):
        if any(dual.has_edge(a,b) for a,b in combinations(seats,2)):
            continue
        k = len(seats)
        seat_sizes[k] += seat_size
        possible = sorted(set(dual) - set(seats) - {j for i in seats for j in dual[i]})
        if not allow_collapse:
            possible = []
        for deep, deep_size, group in _subset_orbits(possible,seat_group):
            d = len(deep)
            witnesses = set(graph) - {v for i in seats+deep for v in faces[i]}
            free = graph.copy()
            blocked = set().union(*(perimeters[i] for i in seats))
            forced = set().union(*(perimeters[i] for i in deep))
            assert not blocked & forced
            free.remove_edges_from(blocked | forced)
            assert free.number_of_edges() == 30-len(blocked)-len(forced)
            assert len(blocked) == 5*k
            identity_bad = ineligible_identity(free) if not deep else None
            edge_fixed = _edge_fixed_counts(free,witnesses,group,identity_bad)
            cut_orbits = []
            for cuts, cut_size, cut_group in _subset_orbits(seats,group):
                t = len(cuts)
                fixed = Counter(edge_fixed[a] for _,a in cut_group)
                order = fixed.total()
                assert seat_size*deep_size*cut_size*order == 120
                types, rem = divmod(sum(mult*f[1] for f,mult in fixed.items()),order)
                assert rem == 0
                marked_types, rem = divmod(sum(mult*f[2] for f,mult in fixed.items()),order)
                assert rem == 0
                grouped[d,k,t] += types
                marked[d,k,t] += marked_types
                cut_orbits.append({"cut_seats":cuts,"symmetry_order":order,
                                   "unmarked_types":types,"marked_B_types":marked_types,
                                   "burnside_terms":[{"edge_cycles":e,"fixed_eligible":good,
                                       "fixed_with_distinguished_B":m,"multiplicity":mult}
                                       for (e,good,m),mult in sorted(fixed.items())]})
            identity = tuple(range(len(faces)))
            row = {"seat_faces":seats,"seat_count":k,"allowed_edges":free.number_of_edges(),
                   "seat_distances":sorted(nx.shortest_path_length(dual,a,b)
                                           for a,b in combinations(seats,2)),
                   "seat_orbit_size":seat_size,"seat_stabilizer_order":len(seat_group),
                   "indexed_eligible_bevel_subsets":edge_fixed[identity][1],"cut_orbits":cut_orbits}
            if deep:
                row.update(deep_faces=deep, forced_edges=len(forced), possible_marks=len(witnesses),
                           deep_orbit_size_with_seats_fixed=deep_size)
                collapsed.append(row)
            else:
                shallow.append(row)
    assert [seat_sizes[i] for i in range(5)] == [1,12,36,20,0]
    assert grouped[0,0,0] == 8969234
    result = {"scope":"Independent cupola seats, optional parallel crown cuts, and edge bevels.",
              "parent_vertex_labels":list(graph), "parent_pentagons":faces, "seat_orbits":shallow,
              "counts_by_cupolas_and_cuts":[{"cupolas":k,"cut":t,"unmarked_types":n,
                  "marked_B_types":marked[d,k,t]} for (d,k,t),n in sorted(grouped.items()) if d == 0],
              "unmarked_types":sum(grouped.values()),"marked_B_types":sum(marked.values())}
    if allow_collapse:
        result.update(scope="Mixed shallow and deep bevels, independent cupola seats, and optional crown cuts.",
                      collapsed_orbits=collapsed, counts_by_deep_cupolas_and_cuts=[
                          {"deep":d,"cupolas":k,"cut":t,"unmarked_types":n,
                           "marked_B_types":marked[d,k,t]} for (d,k,t),n in sorted(grouped.items())])
    return result


def family_orbits():
    """Shallow edge bevels. Seat representatives use platonic(10)'s zero-based faces."""
    return _enumerate(False)


def collapsed_family_orbits():
    """All seat and cut orbits, including zero or more collapsed original faces.

    A distinguished B is an old vertex on no cupola or collapsed face with
    precisely two adjacent bevels selected. Every free edge orbit not meeting
    such an eligible vertex nevertheless contributes a free binary choice.
    """
    return _enumerate(True)


if __name__ == "__main__":
    print(json.dumps(collapsed_family_orbits(), indent=2))
