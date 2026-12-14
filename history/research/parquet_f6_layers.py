"""One-layer extension census for the six-quadrivalent belt.

Run with Python 3.10 and python-flint. Count whole-word assignments, then
test whether they can occur as a layer in a convex parquet polyhedron.
"""

import json
from functools import cache
from itertools import product
from math import prod
from pathlib import Path

from parquet_f6_outer_stars import PATH, START, certificate
from parquet_trivalent_survey import FACES, LABELS, relabel


def get_base():
    path = Path(__file__).resolve().parents[1] / "output" / "parquet-mixed-nine-ring.json"
    prior = json.loads(path.read_text())
    survivor, = [r for r in prior["survivors"] if len(r["degree_four_indices"]) == 6]
    return tuple(prior["face"]), tuple(map(tuple, survivor["corner_states"]))


FACE, STATES = get_base()
SIZE = len(FACE)


@cache
def words(prefix):
    """All rooted oriented corner sequences with this fixed prefix."""
    result = set()
    for face in FACES + tuple((n,) * n for n in set(prefix) & set(LABELS)):
        for direction in (1, -1):
            for start, n in enumerate(face):
                if n == prefix[0]:
                    word = relabel(face, start, direction)
                    if word[:len(prefix)] == prefix:
                        result.add(word)
    return tuple(sorted(result))


def raw_domains():
    # An edge face starts at v_i then v_(i+1). A corner-only face starts
    # at v_i and goes along its right (outgoing-edge-face) spoke first.
    edges = [words((state[-1], STATES[(i+1) % SIZE][0])) for i, state in enumerate(STATES)]
    corners = {i: words((state[1],)) for i, state in enumerate(STATES) if len(state) == 3}
    return edges, corners


def census():
    edges, corners = raw_domains()
    tilted = [i for i, domain in enumerate(edges) if domain[0][:2] == (3, 3)]
    assert tilted == list(range(2, 7))
    free = prod(len(d) for i, d in enumerate(edges) if i not in tilted)
    free *= prod(map(len, corners.values()))
    # Reflection fixes v0 and bisects e4. Four upright edge positions and
    # all six marked corner-only positions come in reflected pairs.
    free_fixed = prod(len(edges[i]) for i in (0, 1))
    free_fixed *= prod(len(corners[i]) for i in (2, 3, 4))
    assert {w for w in edges[4]} == {(3, 3, 3), (3, 3, 6, 6)}
    branches = []
    for branch in product("TZ", repeat=len(tilted)):
        if branch > branch[::-1]:
            continue
        fixed = branch == branch[::-1]
        count = (free + free_fixed) // 2 if fixed else free
        branches.append({"tilted": "".join(branch), "up_to_reflection": count})
    oriented = 2**len(tilted) * free
    fixed = 2**3 * free_fixed
    assert sum(b["up_to_reflection"] for b in branches) == (oriented + fixed) // 2
    assert tuple(STATES[START:START + len(PATH)]) == PATH
    obstruction = certificate()
    assert tuple(obstruction["marked_face"]) == FACE
    assert obstruction["tested_edge"] == [3, 4] and not obstruction["one_layer_extension_types"]
    return {
        "face": FACE,
        "corner_states": STATES,
        "edge_face_domains": edges,
        "corner_only_face_domains": corners,
        "tilted_edge_indices": tilted,
        "tilted_letters": {"T": [3, 3, 3], "Z": [3, 3, 6, 6]},
        "raw_full_face_word_assignments": {
            "oriented": oriented, "reflection_fixed": fixed, "up_to_reflection": (oriented + fixed)//2,
        },
        "raw_full_face_word_assignments_by_tilted_branch": branches,
        "outer_vertex_certificate": obstruction,
        "number_of_extendible_one_layer_types": 0,
        "extendible_one_layer_types": [],
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
