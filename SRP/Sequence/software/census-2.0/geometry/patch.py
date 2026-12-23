"""Gram feasibility of observed corners in a coherently oriented polygonal patch."""

from collections import defaultdict
from . import local_gram


def check(faces, *, max_rounds=4):
    """Retain partial stars and unhandled input. An exclusion can be replayed on the input."""
    arcs = defaultdict(list)
    directed = set()
    for face in faces:
        if len(face) < 3 or any(type(v) is not int for v in face) or len(face) != len(set(face)):
            return dict(excluded=False, reason="unsupported_face", certificate=None)
        for j, v in enumerate(face):
            u = face[(j + 1) % len(face)]
            if (v, u) in directed:
                return dict(excluded=False, reason="inconsistent_orientation", certificate=None)
            directed.add((v, u))
            arcs[v].append((face[j - 1], u, len(face)))
    return check_arcs(arcs, max_rounds)


def check_arcs(arcs, max_rounds):
    # A folded two-sided digon can identify the two exterior neighbors of an edge.
    # Such input is outside the supported patch representation.
    for corners in arcs.values():
        before = {b: a for a, b, _ in corners}
        after = {a: b for a, b, _ in corners}
        if (len(before) != len(corners) or len(after) != len(corners)
                or any(before[u] == after[u] for u in before.keys() & after.keys())):
            return dict(excluded=False, reason="unsupported_star", certificate=None)
    result = local_gram.check({"arcs": arcs}, max_rounds=max_rounds)
    result["certificate"] = ({"test": "patch_gram_v1", "rounds": result["rounds"],
                              "reason": result["reason"]} if result["excluded"] else None)
    return result


def replay(faces, certificate):
    if certificate.get("test") != "patch_gram_v1":
        return False
    result = check(faces, max_rounds=certificate["rounds"])
    return result["excluded"] and result["reason"] == certificate["reason"]
