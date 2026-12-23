"""Shared supervisor lifecycle policy; never changes solver coverage or results.

Only call after a child exits and load_lane has accepted its committed result.
An OPEN result is a mathematical status, not a scheduling stop reason.
"""
from dataclasses import dataclass


# Inventory of every lane launched by folder.supervise. The legacy protocol is
# conservative where a producer does not yet distinguish budget and hard caps.
LANE_LIFECYCLES = {
    "reflection": {"legacy": "bounded_round", "producer": "disk/reflection.py"},
    "equations": {"legacy": "bounded_round", "producer": "disk/pursuit.py"},
    "focus": {"legacy": "park_open", "producer": "disk/focus.py"},
    "rigid-region": {"legacy": "park_open", "producer": "rigid_region.py"},
    "dual-star": {"legacy": "park_open", "producer": "selection/dual_star.py"},
    "classical": {"legacy": "park_open", "producer": "reference.py"},
    "intrinsic": {"legacy": "park_open", "producer": "fold_exact.py"},
    "island": {"legacy": "park_open", "producer": "run_island.py"},
    "regional": {"legacy": "park_open", "producer": "regional.py"},
    "trivalent": {"legacy": "park_open", "producer": "trivalent.py"},
    "contact": {"legacy": "park_open", "producer": "run_contact.py"},
}

SUCCESSFUL_EXITS = frozenset((0, 3, 4))
CONTINUATION_STATES = {
    "time_slice": "resume",
    "depth_limit": "park",
    "row_limit": "park",
    "conditioning_hold": "park",
    "unsupported": "park",
    "exhausted": "park",
}
LEGACY_ACTIONS = {"bounded_round": "resume", "park_open": "park"}


def continuation(states):
    """Aggregate independent remaining tasks without mistaking a cap for a yield.

    Any resumable task keeps this lane eligible. Other tasks remain parked in
    their producer checkpoints; an empty task list has exhausted this allowance.
    """
    reasons = sorted(set(states))
    if any(state not in CONTINUATION_STATES for state in reasons):
        raise ValueError("Unknown continuation state")
    state = "time_slice" if "time_slice" in reasons else reasons[0] if len(reasons) == 1 else "exhausted"
    return {"state": state, "reasons": reasons}


@dataclass(frozen=True)
class Decision:
    action: str
    reason: str


def decide(lane, exit_code, result):
    """Return finish/error/resume/park without changing a result or checkpoint.

    Producers may supply continuation={"state": <CONTINUATION_STATES key>}.
    These are scheduling hints only; complete results still require the normal
    receipt acceptance and no hint can turn an open mathematical result complete.
    """
    if exit_code not in SUCCESSFUL_EXITS:
        return Decision("error", f"child exited {exit_code}")
    if result is None:
        return Decision("park", "no accepted committed result")
    if result.get("complete") is True:
        return Decision("finish", "accepted complete result")
    if result.get("complete") is not False:
        return Decision("park", "missing mathematical completion status")
    if result.get("exhausted") is True:
        return Decision("park", "producer exhausted current allowance")
    profile = LANE_LIFECYCLES.get(lane)
    if profile is None:
        return Decision("park", "unknown lane lifecycle")
    if "continuation" in result:
        continuation = result["continuation"]
        state = continuation.get("state") if isinstance(continuation, dict) else None
        return Decision(CONTINUATION_STATES.get(state, "park"),
                        state if state in CONTINUATION_STATES else "unknown continuation state")
    lifecycle = profile["legacy"]
    return Decision(LEGACY_ACTIONS[lifecycle], lifecycle)
