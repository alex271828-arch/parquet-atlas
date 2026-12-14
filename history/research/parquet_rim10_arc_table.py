"""Build the decagonal free-arc table and compare its joined angular rims with closed witnesses."""
import json
from collections import Counter
from pathlib import Path

from flint import ctx

from parquet_rim8_incidence import bridge_test, reverse_arc, rim_orbits
from parquet_rim8_layer_links import word_domains
from parquet_rim10_arc_witnesses import witness_rims
from parquet_rim10_junctions import junction_census
from parquet_rim10_open_walk import open_walk
from parquet_rim10_strips import (
    adjacent_quadrivalent_gaps, reflected_assignment, shallow_bevel_controls, strip_census,
    strip_vertices, verify_reflection,
)


ROOT = Path(__file__).resolve().parents[1]


def arc_name(path):
    q = (3,4,3)
    twist = ((3,3,4),(4,3,3))
    blocks = (("Y",(q,)+twist+twist+(q,)), ("X",(q,)+twist+(q,)), ("Q",(q,q)),
              ("U",((3,10),(10,3))), ("D",((6,4),(4,6))))
    symbols = []
    while path:
        name, block = next((s,b) for s,b in blocks if path[:len(b)] == b)
        symbols.append(name)
        path = path[len(block):]
    return "".join(symbols)


def arc_rows(n, paths):
    classes, oriented, choices = [], [], {}
    for i,path in enumerate(paths,1):
        verify_reflection(n,path)
        reverse_id = paths.index(reverse_arc(path))+1
        counts, survivors = strip_census(n,path)
        kept, entries = [], []
        for pair in survivors:
            walk = open_walk(strip_vertices(n,path,*pair))
            if walk["survives"]:
                kept.append(pair)
                entries.append({"edge_words":pair[0], "corner_words":pair[1], "open_walk":walk})
        choices[path] = tuple(kept)
        oriented.append({"id":i, "reverse_id":reverse_id, "path":path, "assignments":entries})
        if i <= reverse_id:
            edges,corners = word_domains(path)
            orbits = {min(s,reflected_assignment(*s)) for s in kept} if i==reverse_id else set(kept)
            row = {"id":i, "reverse_id":reverse_id, **counts, "open_walk":len(kept),
                   "surviving_assignments_up_to_reversal":len(orbits),
                   "edge_domain_sizes":list(map(len,edges)), "corner_domain_sizes":list(map(len,corners))}
            if n==10:
                row["word"] = arc_name(path)
            classes.append(row)
    for path,kept in choices.items():
        assert {reflected_assignment(*s) for s in kept} == set(choices[reverse_arc(path)])
    return classes, oriented, choices


def rim_counts(n,paths):
    counts = Counter()
    for triple in rim_orbits(paths):
        arcs = [paths[i] for i in triple]
        if not any(len(s)==3 for p in arcs for s in p):
            counts["entirely_trivalent"] += 1
            continue
        tests = [bridge_test(a[-1],m,b[0],n) for a,m,b in
                 zip(arcs, ((6,6),(6,6),(3,)), arcs[1:]+arcs[:1])]
        stage = next((t for t in ("forced_edge","forced_fold") if t in tests),"passes")
        counts[stage] += 1
    return dict(counts)


def census():
    data = json.loads((ROOT/"output/parquet-sixty-acute-rims.json").read_text())
    paths = {r["n"]:[tuple(map(tuple,p)) for p in r["paths"]] for r in data if r["n"] in (8,10)}
    with ctx.workprec(192):
        control, _, controls = arc_rows(8,paths[8])
        previous = json.loads((ROOT/"output/parquet-rim8-layer-links.json").read_text())
        for row in control:
            for k,v in previous["arc_checks"][str(row["id"])]["counts"].items():
                assert row[k] == v
        joined8 = junction_census(8,paths[8],controls)
        reference = json.loads((ROOT/"output/parquet-rim8-quadrivalent-closures.json").read_text())
        reference_rims = {tuple(r["rim"]) for r in reference["rims"]}
        actual8 = {tuple(r["rim"]) for r in joined8["admitted_rims"]
                   if any(len(s)==3 for i in r["rim"] for s in paths[8][i-1])}
        assert actual8 == reference_rims
        assert joined8["counts"] == {"trivalent":36,"quadrivalent":26}
        classes, oriented, choices = arc_rows(10,paths[10])
        shallow = shallow_bevel_controls()
        assert all(len(pairs)==4 and pairs <= set(choices[p]) for p,pairs in shallow.items())
        positive = witness_rims(paths[10],choices)
        witnessed_assignments = {r["rim"]: tuple(r["oriented_strip_assignment_ids"])
                                 for r in positive["models_by_rim"]}
        joins = junction_census(10,paths[10],choices,witnessed_assignments)
        assert {tuple(r["rim"]) for r in joins["admitted_rims"]} == {
            tuple(r["rim"]) for r in positive["models_by_rim"]}
        assert len(classes)==22 and len(oriented)==34
        return {"panel_size":10,"seed":(3,6,6,6,6),
                "assignment_convention":"Each row counts the listed orientation. The last column also quotients assignments on self-reversing arcs.",
                "word_convention":"U=(3/10,10/3), D=(6/4,4/6), Q=(343,343), X=(343,334,433,343), Y=(343,334,433,334,433,343).",
                "arc_classes":classes, "orientations":oriented, "bridge_screen":rim_counts(10,paths[10]),
                "joined_rims":joins, "positive_rim_witnesses":positive,
                "shallow_bevel_controls":[{"arc_id":paths[10].index(p)+1,
                   "assignment_ids":sorted(1+choices[p].index(s) for s in pairs)} for p,pairs in sorted(shallow.items())],
                "adjacent_Q_obstructions":adjacent_quadrivalent_gaps(),
                "octagonal_control":{"strip_stages_reproduced":True,"bridge_screen":rim_counts(8,paths[8]),
                                     "angular_rims":joined8["counts"]}}


if __name__ == "__main__":
    print(json.dumps(census(),indent=2))
