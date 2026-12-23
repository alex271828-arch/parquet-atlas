"""One marked edge, with the full signed fold constraints shared with k=2,3."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "swift-three-experimental"))
import solve_three

SCHEMA = "swift-one-signed-interval-v1"


def solve(faces, single, *, nodes=3000000, reference=False):
    shared = solve_three.shared
    labels, oriented = shared.walk_two.normalize(faces)
    seed = [labels.index(v) for v in single]
    program, edges, plan = solve_three.three_plan.prepare(oriented, nodes, single=seed)
    record = dict(
        schema=SCHEMA,
        k=1,
        unit_edge_length=1,
        input_labels=labels,
        status="OPEN",
        global_search_complete=False,
        proper_count=None,
        realizations=[],
        certificate={},
    )
    return shared.finish(record, oriented, program, edges, plan, nodes, reference, True, None)
