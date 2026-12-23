"""Stage FDE. Complete distances, refine panels, then test symbolic hinge charts."""

import chart_refinement
from symbolic_support import closure


def prewarm():
    """Build the native kernels before starting the worker pool."""
    from emptiness_support.panels import binary
    binary("panel")
    closure.binary()


def evaluate(faces):
    """An unresolved branch or an arithmetic failure cannot exclude a map."""
    faces = tuple(tuple(face) for face in faces)
    if not faces or any(not 3 <= len(f) <= 11 or len(set(f)) != len(f)
                        or any(type(v) is not int for v in f) for f in faces):
        raise ValueError("expected simple polygon cycles of sizes 3 through 11")
    try:
        panels = chart_refinement.evaluate(faces)
        if panels["excluded"]:
            return panels
        symbolic = closure.evaluate(faces)
    except ArithmeticError:
        return dict(excluded=False, reason="arithmetic_inconclusive", certificate=None)

    return dict(excluded=symbolic["excluded"],
                reason=symbolic["reason"] if symbolic["excluded"] else "cover_inconclusive",
                certificate=symbolic.get("certificate"),
                refined_charts={k:v for k,v in panels.items() if k != "certificate"},
                symbolic_charts={k:v for k,v in symbolic.items() if k != "certificate"})


def replay(faces, proof):
    """Reconstruct the recorded geometric exclusion from the bound input."""
    if not isinstance(proof, dict):
        return False
    try:
        if proof.get("format") == chart_refinement.FORMAT:
            return chart_refinement.replay(faces, proof)
        if proof.get("format") == closure.FORMAT:
            return closure.replay(faces, proof)
        return False
    except (ArithmeticError, KeyError, IndexError, TypeError, ValueError):
        return False
