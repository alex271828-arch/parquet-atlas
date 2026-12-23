"""First geometric emptiness tests on closed SRP face cycles, maximum size 3--11."""
from standard_support.certificates import fingerprint
from emptiness_support.belts import map_stars, check as check_belts


def prewarm():
    """Prepare the process-local compiled kernels before dispatching FE batches."""
    from emptiness_support import panels
    from star_support.unsigned import GRIDS, native
    for kind in ("panel", "mirror"):
        panels.native(kind)
    for bins in GRIDS:
        native(bins)


def evaluate(faces):
    """Use a fixed Arb precision for reproducible, process-local geometric decisions."""
    from flint import ctx
    try:
        with ctx.workprec(120):
            return _evaluate(faces)
    except ArithmeticError as exc:
        # A missing enclosure cannot prove nonexistence. Native/parsing
        # failures propagate to the driver and may never become exclusions.
        return dict(excluded=False, reason="arithmetic_inconclusive",
                    method="first-emptiness-v2.1", input_sha256=fingerprint(faces),
                    routes={}, detail=str(exc))


def _evaluate(faces):
    """An exclusion requires a fully disproved geometric subsystem."""
    if not faces or any(not 3 <= len(f) <= 11 or len(f) != len(set(f)) or
                        any(type(v) is not int or v < 0 for v in f) for f in faces):
        raise ValueError("FE expects polygon face cycles with sizes 3 through 11 and distinct integer labels")
    ident = fingerprint(faces)
    reports = {}
    def result(excluded, reason):
        return dict(excluded=excluded, reason=reason, method="first-emptiness-v2.1",
                    input_sha256=ident, routes=reports)

    try:
        stars = map_stars(faces)
    except ValueError as exc:
        return result(False, "unsupported_vertex_links_"+str(exc).replace(" ", "_"))

    from emptiness_support.fragments import check as fragments
    report = fragments(stars)
    if report["status"] == "empty":
        reports["fragments"] = report
        return result(True, report["method"])
    reports["fragments"] = {key:report[key] for key in ("status","domain_updates")}

    from star_support.unsigned import check as shared_stars
    quick = shared_stars(faces,grids=(128,),budgets=(24,))
    reports["quick_shared_stars"] = quick
    if quick["excluded"]:
        return result(True,quick["reason"])
    report = check_belts(faces, stars)
    reports["coupled_belts"] = report
    if report["excluded"]:
        return result(True, report["reason"])
    from emptiness_support.folded_belt import check as folded_belt
    report = folded_belt(faces)
    reports["folded_polygon_belt"] = report
    if report["excluded"]:
        return result(True,report["reason"])
    from emptiness_support.panels import check as panels
    report = panels(faces,with_pins=True)
    reports["panels_and_mirrors"] = report
    if report["excluded"]:
        return result(True,report["reason"])
    network = shared_stars(faces,pins=report.get("hinge_pins",[]))
    reports["shared_star_network"] = network
    return result(network["excluded"],network["reason"] if network["excluded"] else "undecided")

def replay(faces, receipt):
    """Recompute a recorded exclusion on the bound face cycles."""
    from json import dumps, loads
    if not isinstance(receipt, dict) or receipt.get("excluded") is not True:
        return False
    if receipt.get("input_sha256") != fingerprint(faces):
        return False
    actual = evaluate(faces)
    return actual["excluded"] and loads(dumps(actual)) == loads(dumps(receipt))
