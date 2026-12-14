"""Geometric lower bounds and exceptional controls for three layers of (33,20,24)."""
import json
from collections import Counter
from functools import cache
from itertools import product

from flint import ctx

from parquet_rim8_control_closures import read_mark
from parquet_rim10_diminished import replace_cupola, solid
from parquet_rim10_family_geometry import cut_crowns
from parquet_rim10_family_layers import BLOCKS, ROOT, corner_facet, crossing_facet, read_assignments, reflect_layer
from parquet_rim10_family_markings import marked_frame, seat_extensions
from parquet_rim10_search import census, digest
from parquet_rim10_search_disks import rim_cases
from parquet_rim10_search_topology import map_code


RIM = (33,20,24)
BRIDGES = ((3,6,6,3), (3,6,6,3), (6,3,6,3))
TARGETS = {(1,i,1) for i in (1,2,4)}


def lower_bounds(ids, reflections):
    """Burnside over hidden bevels, crown cuts, and a possible removal center."""
    frame = marked_frame()
    _, _, positions, boundaries, mirror, _ = frame
    visible = "DDUUUUUDD"
    crossing = []
    for i in (0,1,3,4,6,7):
        edge, = boundaries[positions[i][1]] & boundaries[positions[i+1][1]]
        crossing.append(edge)

    @cache
    def strip(names, thirds):
        blocks, faces = zip(*(BLOCKS[s] for s in names))
        words = (faces[0],corner_facet(*names[:2],thirds[0]),faces[1],
                 corner_facet(*names[1:],thirds[1]),faces[2])
        return ids[sum(blocks,()),words,((),)*6]

    indexed, fixed = Counter(), Counter()
    for setup in seat_extensions(*frame)[frozenset()]:
        if any(visible[i] != "D" for i in setup["required_D_positions"]):
            continue
        free = set(setup["free_edges"])
        hidden = free - set(crossing)
        forced = {e for j in setup["deep"] for e in boundaries[j]}
        names = tuple("P" if j in setup["deep"] else b for b,(_,j) in zip(visible,positions))
        bridges = tuple(crossing_facet(names[k],names[(k+1)%9],k!=8) for k in (2,5,8))
        active = sorted(free & set(crossing))
        seats = len(setup["cupolas"])
        for bits in product((False,True), repeat=len(active)):
            selected = {e for e,b in zip(active,bits) if b}
            thirds = tuple(e in (selected|forced) for e in crossing)
            strips = tuple(strip(names[3*i:3*i+3],thirds[2*i:2*i+2]) for i in range(3))
            raw = strips,bridges
            layer = min(raw,reflect_layer(raw,reflections))
            indexes = tuple(i for _,i in layer[0])
            if indexes not in TARGETS or layer[1] != BRIDGES:
                continue
            indexed[indexes,False] += 2**(len(hidden)+seats)
            indexed[indexes,True] += len(setup.get("removable_centers",())) * 2**len(hidden)
            if "fixed_seats" in setup and selected == {mirror[e] for e in selected}:
                assert raw == reflect_layer(raw,reflections)
                edge_orbits = (len(hidden)+sum(mirror[e]==e for e in hidden))//2
                seat_orbits = (seats+setup["fixed_seats"])//2
                fixed[indexes,False] += 2**(edge_orbits+seat_orbits)
                fixed[indexes,True] += setup.get("fixed_removable_centers",0) * 2**edge_orbits
    totals = {}
    for key in indexed:
        totals[key], remainder = divmod(indexed[key]+fixed[key],2)
        assert remainder == 0
    return totals


def exceptional_controls(ids, reflections):
    """Read the three phases on each of the three marked bevel orbits."""
    frame = marked_frame()
    removable, = (s for s in seat_extensions(*frame)[frozenset()] if s.get("removable_centers")
                  and set(s["required_D_positions"]) <= {0,1,7,8})
    first,second = removable["free_edges"]
    assert frame[4][first] == second
    by_layer = {}
    for extra in ((), (first,), (first,second)):
        (center,), _, names, pts, faces, _ = solid(True,extra_bevels=extra)
        base = names.index(("panel",center))
        seed = names.index(("vertex",0))
        ring,_ = faces[base]
        phase, = (k for k in (0,1) if any(w==(5,)*5 and {ring[k],ring[k+1]} <= set(r) for r,w in faces))
        cap_points, whole, crown = replace_cupola(pts,faces,base,phase)
        _, cut = cut_crowns(cap_points,whole,[crown])
        # Only appended crown vertices are renumbered by the horizontal cut.
        seed_ring = set(faces[seed][0])
        for label,model in (("diminished",faces),("whole_gyrated",whole),("cut_gyrated",cut)):
            mark, = (i for i,(r,_) in enumerate(model) if set(r)==seed_ring)
            paths,edges,corners = read_mark(model,mark,n=10)
            assert not any(corners)
            strips = tuple(ids[p,tuple(w for _,w in edges[6*i:6*i+5]),((),)*6] for i,p in enumerate(paths))
            raw = strips,tuple(edges[j][1] for j in (5,11,17))
            strips,bridges = min(raw,reflect_layer(raw,reflections))
            assert tuple(j for j,_ in strips) == RIM and bridges == BRIDGES
            key = tuple(i for _,i in strips)
            by_layer.setdefault(key,{})[label] = (digest(map_code(model,mark)),digest(map_code(model,None)))
    assert set(by_layer)==TARGETS and all(len(models)==3 for models in by_layer.values())
    return by_layer


def verify(reports):
    """Compare three single-layer census dictionaries; return JSON-safe evidence."""
    data = json.loads((ROOT/"output/parquet-rim10-arc-table.json").read_text())
    ids,reflections = read_assignments(data)
    with ctx.workprec(192):
        counts = lower_bounds(ids,reflections)
        controls = exceptional_controls(ids,reflections)
    rows, unmarked = [], set()
    for report in reports:
        assert tuple(report["rim"])==RIM and not report["unresolved_boundaries"]
        row, = report["assignments"]
        key = tuple(row["strip_assignments"])
        assert key in TARGETS and tuple(map(tuple,row["bridge_words"]))==BRIDGES
        ordinary, each = counts[key,False], counts[key,True]
        assert each==1 and report["marked_maps"] == ordinary+3*each
        found = row["closed_marked_to_unmarked"]
        for marked,unmarked_id in controls[key].values():
            assert found[marked]==unmarked_id
        unmarked.update(found.values())
        rows.append({"strip_assignments":key,"ordinary_family_marked":ordinary,
                     "marked_per_exceptional_family":each,"certified_marked_types":ordinary+3*each,
                     "matched_marked_and_unmarked_control_ids":controls[key]})
    assert len(rows)==3 and {tuple(r["strip_assignments"]) for r in rows}==TARGETS
    return {"rim":RIM,"bridge_words":BRIDGES,"layers":sorted(rows,key=lambda r:r["strip_assignments"]),
            "distinct_unmarked_types":len(unmarked)}


def selected_layer_census():
    reports = [census(RIM, strip_filter=triple) for triple in sorted(TARGETS)]
    checks = verify(reports)
    assignments = [report["assignments"][0] for report in reports]
    marked = {key for row in assignments for key in row["closed_marked_to_unmarked"]}
    return {"rim":RIM, "scope":"three selected first layers", "first_layers":len(assignments),
            "total_first_layers_on_rim":len(rim_cases(RIM)), "marked_maps":len(marked),
            "unmarked_maps":checks["distinct_unmarked_types"], "nodes":sum(r["nodes"] for r in reports),
            "unresolved_boundaries":0, "exhaustive_realized_result_for_selected_layers":True,
            "verification":checks, "assignments":assignments}


if __name__ == "__main__":
    print(json.dumps(selected_layer_census(), indent=2))
