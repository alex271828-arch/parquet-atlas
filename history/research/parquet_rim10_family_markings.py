"""Count bevel, cupola and collapsed-panel choices above each marked decagonal rim."""
import json
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

import networkx as nx

from parquet_rim8_control_closures import read_face
from parquet_rim8_incidence import reverse_arc
from parquet_rim10_arc_witnesses import regular_parent


ROOT = Path(__file__).resolve().parents[1]
BLOCKS = {((3,10),(10,3)):"U", ((6,4),(4,6)):"D", ((3,4,3),(3,4,3)):"Q"}


def marked_frame():
    """Return the fixed edges, nine oriented rim positions, cupola seats and reflection."""
    _, faces, remnants, seed_edges = regular_parent()
    original = set(remnants)
    back = {frozenset(r):e for e,r in remnants.items()}
    panels = {j:set(r) for j,(r,w) in enumerate(faces) if w == (10,)*10}
    boundaries = {j:frozenset(e for e,r in remnants.items() if set(r) <= vertices)
                  for j,vertices in panels.items()}
    ring, _ = faces[0]
    acute = next(v for v in remnants[seed_edges[2]] if v in ring)
    k = ring.index(acute)
    ring = ring[k:] + ring[:k]
    fixed_panels, positions = set(), []
    for a,b in zip(ring,ring[1:]+ring[:1]):
        panel, = (j for j,vertices in panels.items() if {a,b} <= vertices)
        fixed_panels.add(panel)
        arc, _ = read_face(faces[panel],b,a)
        for i in (3,5,7):
            edge = back[frozenset((arc[i],arc[i+1]))]
            seat, = (j for j,edges in boundaries.items() if j != panel and edge in edges)
            positions.append((edge,seat))
    wedge = set(seed_edges) | {e for e,_ in positions}
    active = sorted(panels.keys() - fixed_panels)
    assert len(positions) == 9 and len(wedge) == 12 and len(active) == 9
    vertex_faces = {j:frozenset(v for edge in boundaries[j] for v in edge) for j in active}
    by_vertices = {vs:j for j,vs in vertex_faces.items()}
    g = nx.Graph(list(original))
    perm, = (p for p in nx.isomorphism.GraphMatcher(g,g).isomorphisms_iter()
             if p[0]==0 and p[seed_edges[2][1]]==seed_edges[2][1]
             and any(p[i]!=i for i in p))
    edge_flip = {e:tuple(sorted(perm[v] for v in e)) for e in original}
    seat_flip = {j:by_vertices[frozenset(perm[v] for v in vs)] for j,vs in vertex_faces.items()}
    assert [(edge_flip[e],seat_flip[j]) for e,j in positions] == positions[::-1]
    return original, wedge, positions, {j:boundaries[j] for j in active}, edge_flip, seat_flip


def seat_extensions(original, wedge, positions, boundaries, edge_flip, seat_flip):
    """Index indexed (cupola, collapse) decorations by the visible cupola set.

    Faces incident to the seed are already absent from boundaries. Deep panels
    may touch one another, so their forced edges are taken as a set union.
    """
    visible = {j for _,j in positions}
    # The full closed neighborhood of an old pentagon has six members.
    # All six must be available outside the three panels around the mark.
    neighborhoods = {j:{k for k in boundaries if boundaries[j] & boundaries[k]}
                     for j in boundaries}
    removable = {j:s for j,s in neighborhoods.items() if len(s)==6}
    assert len(removable)==3
    extensions = {}
    for h in range(4):
        for chosen in combinations(boundaries,h):
            if any(boundaries[a] & boundaries[b] for a,b in combinations(chosen,2)):
                continue
            key = frozenset(chosen) & visible
            protected = frozenset(e for j in chosen for e in boundaries[j])
            possible = [j for j,edges in boundaries.items() if not edges & protected]
            q = sum(j in key for _,j in positions)
            assert len(protected) == 5*h
            for d in range(len(possible)+1):
                for deep in combinations(possible,d):
                    forced = frozenset(e for j in deep for e in boundaries[j])
                    required = tuple(i for i,(e,_) in enumerate(positions) if e in forced)
                    assert forced & wedge == {positions[i][0] for i in required}
                    free = original - (wedge | protected | forced)
                    assert len(free) == 18-5*h+q-len(forced)+len(required)
                    row = {"cupolas":chosen, "deep":deep, "required_D_positions":required,
                           "free_edges":sorted(free)}
                    centers = sorted(j for j,s in removable.items() if s.issubset(deep))
                    if centers:
                        assert not chosen
                        row["removable_centers"] = centers
                    if (set(chosen) == {seat_flip[j] for j in chosen}
                            and set(deep) == {seat_flip[j] for j in deep}):
                        assert {edge_flip[e] for e in free} == free
                        row["fixed_seats"] = sum(seat_flip[j]==j for j in chosen)
                        row["free_edge_orbits"] = (len(free)+sum(edge_flip[e]==e for e in free))//2
                        if centers:
                            row["fixed_removable_centers"] = sum(seat_flip[j]==j for j in centers)
                    extensions.setdefault(key,[]).append(row)
    assert not any(all(not boundaries[a]&boundaries[b] for a,b in combinations(four,2))
                   for four in combinations(boundaries,4))
    return extensions


def count_rim(rim, reflected_rim, bits, positions, extensions):
    selected = frozenset(j for state,(_,j) in zip(bits,positions) if state=="Q")
    assert all((j in selected) == (state=="Q") for state,(_,j) in zip(bits,positions))
    symmetric = rim == reflected_rim
    oriented, fixed, counts = Counter(), Counter(), Counter()
    diminished, diminished_fixed = 0, 0
    for setup in extensions[selected]:
        if any(bits[i] != "D" for i in setup["required_D_positions"]):
            continue
        h, d = len(setup["cupolas"]), len(setup["deep"])
        f = len(setup["free_edges"])
        counts[d,h,f] += 1
        diminished += len(setup.get("removable_centers",())) * (1<<f)
        for cut in range(h+1):
            oriented[d,h,cut] += comb(h,cut) * (1<<f)
        if symmetric and "fixed_seats" in setup:
            diminished_fixed += setup.get("fixed_removable_centers",0) * (1<<setup["free_edge_orbits"])
            singles = setup["fixed_seats"]
            pairs = (h-singles)//2
            for i in range(singles+1):
                for j in range(pairs+1):
                    fixed[d,h,i+2*j] += comb(singles,i)*comb(pairs,j)*(1<<setup["free_edge_orbits"])
    quotient = {}
    for key,count in oriented.items():
        if symmetric:
            count, remainder = divmod(count+fixed[key],2)
            assert not remainder
        quotient[key] = count
    if symmetric:
        diminished,remainder = divmod(diminished+diminished_fixed,2)
        assert not remainder
    row = {"rim":rim,"blocks":" ".join(bits[i:i+3] for i in (0,3,6)),
           "fixed_visible_cupola_seats":sorted(selected),"reflection_symmetric":symmetric,
           "oriented_marked_closures":sum(oriented.values()),
           "marked_closures_up_to_reflection":sum(quotient.values()),
           "removed_cupola_marked_types":diminished,
           "whole_gyrated_marked_types":diminished,
           "cut_gyrated_marked_types":diminished,
           "all_family_marked_types":sum(quotient.values())+3*diminished,"families":[]}
    for d,h in sorted({(d,h) for d,h,_ in counts}):
        row["families"].append({
            "deep":d,"cupolas":h,
            "setups_by_free_edges":{f:n for (dd,hh,f),n in sorted(counts.items()) if (dd,hh)==(d,h)},
            "oriented_by_cut_count":[oriented[d,h,c] for c in range(h+1)],
            "marked_up_to_reflection_by_cut_count":[quotient[d,h,c] for c in range(h+1)]})
    return row, quotient


def census():
    arc_table = json.loads((ROOT/"output/parquet-rim10-arc-table.json").read_text())
    paths = [tuple(map(tuple,r["path"])) for r in arc_table["orientations"]]
    reverse = {i+1:paths.index(reverse_arc(p))+1 for i,p in enumerate(paths)}
    frame = marked_frame()
    _, _, positions, _, _, _ = frame
    extensions = seat_extensions(*frame)
    rows, marked = [], Counter()
    for r in arc_table["joined_rims"]["admitted_rims"]:
        rim = tuple(r["rim"])
        mirror = tuple(reverse[i] for i in reversed(rim))
        bits = "".join(BLOCKS[p[j:j+2]] for i in rim for p in (paths[i-1],) for j in (0,2,4))
        row, count = count_rim(rim,mirror,bits,positions,extensions)
        rows.append(row)
        marked.update(count)
    assert len(rows)==1258
    diminished = sum(row["removed_cupola_marked_types"] for row in rows)
    return {"marked_equivalence":"distinguished B, allowing its traversal to reverse",
            "family_convention":("marked_types and marked_closures_up_to_reflection count the mixed bevel "
                                 "and cupola construction. Each single diminution, whole gyration, and cut "
                                 "gyration has the same compatible markings; all_family_marked_types "
                                 "includes the original construction and all three disjoint families."),
            "visible_positions":[{"edge":e,"outside_face":j} for e,j in positions],
            "face_labels":"Panel label 20+i corresponds to face i in platonic(10).",
            "seat_extensions":[{"visible_seats":sorted(k),"decorations":v}
                               for k,v in sorted(extensions.items(),key=lambda item:tuple(sorted(item[0])))],
            "marked_types":sum(marked.values()),
            "removed_cupola_marked_types":diminished,
            "whole_gyrated_marked_types":diminished,
            "cut_gyrated_marked_types":diminished,
            "all_family_marked_types":sum(marked.values())+3*diminished,
            "marked_by_deep_cupolas_and_cuts":[{"deep":d,"cupolas":h,"cut":c,"marked":n}
                                               for (d,h,c),n in sorted(marked.items())],
            "rims":rows}


if __name__ == "__main__":
    print(json.dumps(census(),indent=2))
