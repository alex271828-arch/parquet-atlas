"""One validated face map per process, with a single deterministic branch for each k."""

from pathlib import Path
import sys

SOFTWARE = Path(__file__).resolve().parents[1]
ENGINES = ("zero", "one", "two", "three")


def run(faces, k, reference, seed=None):
    # Each engine imports its own geometry and native libraries by bare name.
    if k == 1 and seed is not None:
        import signed_one

        return signed_one.solve(faces, seed, reference=reference)
    folder = SOFTWARE / f"swift-{ENGINES[k]}-experimental"
    sys.path.insert(0, str(folder / "interval" if k == 1 else folder))
    if k == 0:
        import solve_zero

        try:
            return solve_zero.solve(faces)
        except solve_zero.runtime.Unresolved as error:
            return dict(
                schema="swift-zero-experiment-v1",
                status="OPEN",
                global_search_complete=False,
                k=0,
                proper_count=None,
                realizations=[],
                reason=str(error),
                unit_edge_length=1,
            )
    if k == 1:
        import walk_one

        return walk_one.solve(faces, universal=True)
    if k == 2:
        import hinge_solver

        return hinge_solver.solve(faces, refined=True, reference=reference)
    import solve_three

    return solve_three.solve(faces, reference=reference)


def needs_isolation(faces, identity, proof_schema):
    k = identity["k"]
    return k == 0 or (
        k == 1
        and (
            max(map(len, faces)) > 5
            or len(identity["input_labels"]) > 63
            or proof_schema == "swift-one-interval-v1"
        )
    )


def solve(faces, identity, reference=False, proof_schema=None):
    k = identity["k"]
    if k >= len(ENGINES):
        return dict(
            identity,
            engine=None,
            engine_schema=None,
            status="OPEN",
            proper_count=None,
            realizations=[],
            reason="No engine for this hinge count",
            global_search_complete=False,
            certificate={},
        )
    seed = None
    labels = identity["input_labels"]
    numbering = {v: i for i, v in enumerate(labels)}
    if k == 1 and not needs_isolation(faces, identity, proof_schema):
        seed = [numbering[v] for v in identity["marking"]["seeds"][0]]
    normalized = [[numbering[v] for v in face] for face in faces]
    body = run(normalized, k, reference, seed)
    status = body.pop("status")
    done = body.pop("global_search_complete")
    items = body.pop("realizations")
    count = body.pop("proper_count")
    if status not in ("COMPLETE", "EMPTY", "OPEN") or done is not (status != "OPEN"):
        raise ArithmeticError("Inconsistent coverage flag")
    if (done and (count != len(items) or (status == "EMPTY") != (count == 0))) or (
        not done and (items or count is not None)
    ):
        raise ArithmeticError("Inconsistent realization count")
    if body.pop("input_labels", list(range(len(labels)))) != list(range(len(labels))):
        raise ArithmeticError("Unexpected vertex numbering")
    body.pop("candidate_id", None)
    for name in ("k", "unit_edge_length"):
        if body.pop(name, identity[name]) != identity[name]:
            raise ArithmeticError("Engine disagrees with " + name)
    for name in ("case", "faces", "elapsed_seconds"):
        body.pop(name, None)
    for step in body.get("attempts", []):
        step.pop("elapsed_seconds", None)
    for item in items:
        if k == 0:
            if item["interior_vertices"] != len(item["interior_labels"]):
                raise ArithmeticError("Interior count mismatch")
            item["interior_vertices"] = item.pop("interior_labels")
            item["coordinates"] = item.pop("coordinates_exact")
        if not item["proper_embedding"] or not item["kernel_nonempty"]:
            raise ArithmeticError("Unverified realization")
    items.sort(key=lambda item: len(item["interior_vertices"]))
    report = dict(
        identity,
        engine=ENGINES[k],
        engine_schema=body.pop("schema"),
        status=status,
        global_search_complete=done,
        proper_count=count,
        realizations=items,
        reason=body.pop("reason", "finite construction exhausted"),
        certificate=body.pop("certificate", {}),
    )
    if k == 0:
        report["certificate"] = body
    else:
        report["details"] = body
    return report
