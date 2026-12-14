"""Match all boundary folds for the six reflected assignments on octagonal rim (3,6,5)."""
import json
from itertools import product

from flint import ctx

from parquet_layer_links import fold_cosine
from parquet_mixed_chains import REAL
from parquet_rim8_boundary import boundary_chains, oriented_disk
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_fold_walk import exterior_sectors, full_words_possible, matching_cycles
from parquet_rim8_frames import face_frames
from parquet_rim8_layer_links import assignment_obstruction, word_domains
from parquet_rim8_lengths import CATALOGUE, exact_lengths, identify, intervals, patch
from parquet_rim365_exhaustion import saturation
from parquet_rim365_witnesses import check_geometric_walk, coordinate_models, witnesses


RIM = (3, 6, 5)
TRIANGLE = (3, 3, 3)
TRAPEZOID = (3, 3, 6, 6)


def assignments(arcs=None):
    """Enumerate all whole-face choices after the three separate strip tests."""
    if arcs is None:
        arcs = octagonal_arcs()
    paths = tuple(arcs[i-1] for i in RIM)
    strips = []
    for path in paths:
        edge_domains, corner_domains = word_domains(path)
        assert all(len(d) == 1 for d in corner_domains)
        corners = tuple(d[0] for d in corner_domains)
        strips.append([edges for edges in product(*edge_domains)
                       if assignment_obstruction(path,edges,corners) is None])
    bridges = []
    for _,segment in tuple(intervals(paths))[3::4]:
        word, = (w for w in CATALOGUE.corner_words(segment[0]) if w[:len(segment)] == segment)
        bridges.append(word)
    assert tuple(map(len,strips)) == (2,2,2)
    for choices in product(*strips):
        words = tuple(w for strip,bridge in zip(choices,bridges) for w in (*strip,bridge))
        name = ''.join({TRIANGLE: 'T', TRAPEZOID: 'Z'}[words[i]] for i in (0,5,10))
        yield name, paths, words


def build_disk(paths, words):
    faces, glues = patch(paths, interval_words=words)
    model = identify(faces,glues,enforce=True)
    assert model is not None and exact_lengths(model)
    return oriented_disk(model, face_frames(paths), join_coincident_rays=True)


def test_assignment(paths, words, model):
    facets = build_disk(paths,words)
    _, boundary = boundary_chains(facets)
    pure = next(matching_cycles(boundary,relax_anchor_labels=True), None)
    assert pure and all(exterior_sectors(v,s) for v,s in zip(boundary,pure))
    assert all(a[3] == b[1] for a,b in zip(pure,pure[1:]+pure[:1]))
    cycles = list(matching_cycles(boundary))
    whole = [p for p in cycles if full_words_possible(p)]
    failed = []
    for j, (left,right) in enumerate(zip(pure,pure[1:]+pure[:1])):
        if not CATALOGUE.admits_edge(left[2], right[0]):
            k = (j+1) % len(pure)
            failed.append({"edge_end_indices": (j,k), "known_fans": (boundary[j].labels,boundary[k].labels),
                           "exterior_corners": (left[2],right[0]), "fold_cosine": repr(fold_cosine(left[3]))})
            assert {left[2],right[0]} == {4,8} and fold_cosine(left[3]) == -1/REAL(2).sqrt()
    selected = whole[0] if whole else pure
    links = [exterior_sectors(v,s) for v,s in zip(boundary,selected)]
    assert all(len(options) == 1 for options in links)
    completions = [saturation(facets,p,model[1] if model else None) for p in whole]
    if model is not None:
        assert check_geometric_walk(model,boundary,whole)
    for extension in completions:
        assert all(n == 1 for n in extension["exterior_face_menu_sizes"])
        assert len(extension["labelled_maps"]) == 1 and extension["labelled_maps"][0][0] == "closed"
    return {"interval_words": words, "boundary_edges": len(boundary),
            "fold_equalities_alone_have_exact_witness": True,
            "cycles_matching_folds_and_edge_labels": len(cycles),
            "cycles_admitting_whole_face_words": len(whole),
            "incompatible_edges_on_fold_witness": failed,
            "exhaustive_exterior_facet_assignments": completions,
            "boundary_witness": [
                {"known_sectors": v.labels, "known_internal_cosines": [repr(fold_cosine(i)) for i in v.folds],
                 "exterior_sectors_outgoing_to_incoming": extra[0],
                 "outgoing_rim_cosine": repr(fold_cosine(s[3]))}
                for v,s,extra in zip(boundary,selected,links)]}


def census(arcs=None, control_codes=None):
    if arcs is None:
        arcs = octagonal_arcs()
    with ctx.workprec(192):
        coordinates = coordinate_models(arcs)
        results = {name:test_assignment(paths,words,coordinates.get(name)) for name,paths,words in assignments(arcs)}
        models = witnesses(coordinates,control_codes)
    assert len(results) == 8
    assert set(models) == {name for name,r in results.items() if r["cycles_admitting_whole_face_words"]}
    for name, row in results.items():
        reflected = results[name[::-1]]
        for k in ("boundary_edges", "cycles_matching_folds_and_edge_labels", "cycles_admitting_whole_face_words"):
            assert row[k] == reflected[k]
        assert row["cycles_admitting_whole_face_words"] == int(name in models)
        if name in models:
            ext, = row["exhaustive_exterior_facet_assignments"]
            assert ext["labelled_maps"] == [("closed", models[name]["unmarked_map_sha256"])]
    return {"rim": RIM, "assignments_up_to_reflection": {n:r for n,r in results.items() if n <= n[::-1]},
            "certified_closed_maps": models, "known_controls": ["TTT","TZT"],
            "new_closed_types": ["ZTZ","ZZZ"], "exact_unmarked_types_for_rim": len(models),
            "extendable_open_boundaries": []}


if __name__ == "__main__":
    print(json.dumps(census(),indent=2))
