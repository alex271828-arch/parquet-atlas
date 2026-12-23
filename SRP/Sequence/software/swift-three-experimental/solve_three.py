"""Swift Three uses the common signed interval cover with a triangular seed."""

from pathlib import Path
import json
import sys

TWO = Path(__file__).resolve().parents[1] / "swift-two-experimental"
sys.path.insert(0, str(TWO))
import hinge_solver as shared
import three_plan

SCHEMA = "swift-three-signed-interval-v2"


def solve(faces, *, nodes=3000000, trace=None, reference=False):
    if type(nodes) is not int or not 0 <= nodes < 2**64:
        raise ValueError("Invalid node bound")
    labels, oriented = shared.walk_two.normalize(faces)
    program, edges, plan = three_plan.prepare(oriented, nodes)
    if trace:
        trace(plan)
    record = dict(
        schema=SCHEMA,
        k=3,
        unit_edge_length=1,
        input_labels=labels,
        status="OPEN",
        global_search_complete=False,
        proper_count=None,
        realizations=[],
        certificate={},
    )
    return shared.finish(record, oriented, program, edges, plan, nodes, reference, True, trace)


def replay(faces, saved):
    if (
        saved.get("schema") != SCHEMA
        or saved.get("status") not in ("EMPTY", "COMPLETE")
        or not saved.get("global_search_complete")
    ):
        raise ValueError("Expected a Swift Three decision")
    fresh = solve(faces, nodes=saved["certificate"]["node_limit"], reference=True)
    for field, value in json.loads(json.dumps(fresh)).items():
        if saved.get(field) != value:
            raise ValueError(f"Swift Three replay differs in {field}")
    return fresh
