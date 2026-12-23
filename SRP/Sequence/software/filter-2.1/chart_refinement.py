"""Deeper panel covers on rooted hinges with additional distance constraints.

Every eligible edge is rooted at both ends and, for equal-size incident
faces, on both sides. A breadth-first traversal in cyclic incidence order
produces a rooted-map code. Equal codes yield isomorphic marked hinges.
The first six representatives are chosen across incident face sizes.

The squared distance from a fixed point to vertices of a regular face is
affine in their planar positions, because they lie on a circle. Metric
completion uses three known distances to bound others; the resulting
outward dyadic bounds feed extra checks as vertices are placed. All checks
are necessary for the whole input map. The direct_plan_faces field of a
certificate lists the cofacial suppliers of the original plan. Its input
digest also binds the complete set of faces used in metric completion.

The native cover tests depth 25, at most 32,768 dyadic chart cells and 800
placement calls per cell. Every unexamined branch keeps its candidate.
A winning partition tiles both hinge charts and is reconstructed by replay.
"""
from itertools import islice
from math import inf, nextafter
import sys

from flint import ctx
from deeper_support import intervals as I
from emptiness_support.panel_plans import FacePatch, chord_table, rooted_faces
from emptiness_support.panels import cover
from metric_completion import augment, metric
from standard_support.certificates import fingerprint

FORMAT = "refined-hinge-charts-v1"
PANEL_LIMIT = 6
BUDGET = dict(depth_limit=25, cell_limit=32768, visit_limit=800)


def distance_checks(steps, labels, extra):
    """Use derived interval distances as checks only. Equality rules keep exact chord codes."""
    base = chord_table().splitlines()
    initial_count = int(base[0])
    intervals = {}
    known = {}
    checked = 0
    result = []
    for op, checks in steps:
        vertex = labels[op[1]]
        attached = list(checks)
        for other, bound in extra.get(vertex, {}).items():
            if other not in known:
                continue
            if bound not in intervals and initial_count+len(intervals) >= 127:
                continue
            code = intervals.setdefault(bound, initial_count+1+len(intervals))
            attached.append((known[other],code))
            checked += 1
        result.append((op,attached))
        known[vertex] = op[1]
    rows = list(base[1:])
    for low, high in intervals:
        # A zero dyadic endpoint converts exactly. Avoid subnormal text that
        # some standard C++ streams reject on macOS.
        left = 0.0 if low == 0 else nextafter(low/I.S,-inf)
        right = 0.0 if high == 0 else nextafter(high/I.S,inf)
        rows.append(f"{left} {right}")
    return result, str(len(rows))+"\n"+"\n".join(rows)+"\n", checked


def rooted_hinges(patch):
    """One representative per rooted two-face chart up to map automorphisms."""
    views = {}
    for edge, adjacent in patch.edges.items():
        if len(adjacent) != 2:
            continue
        a,b = adjacent
        if patch.face_sets[a] & patch.face_sets[b] != set(edge):
            continue
        # Mark the larger polygon first. Include both orientations of the hinge,
        # and both choices of fixed face if they have the same size.
        length = max(len(patch.faces[a]),len(patch.faces[b]))
        choices = []
        for fixed in adjacent:
            if len(patch.faces[fixed]) != length:
                continue
            for u,v in (edge,edge[::-1]):
                cycles,labels,face_ids = rooted_faces(patch,fixed,u,v)
                other = next(fi for fi in adjacent if fi != fixed)
                bindex = face_ids.index(other)
                choices.append(((cycles,bindex), labels,face_ids))
        key, labels, face_ids = min(choices,key=lambda row:row[0])
        if key not in views:
            fixed, hinged = face_ids[0], face_ids[key[1]]
            views[key] = (patch.score_seed(fixed,hinged),labels,face_ids)
    # Select across different incident polygon pairs before taking lower-ranked
    # hinges within a pair. A seed score estimates how many constraints it exposes.
    groups = {}
    for key,(score,labels,face_ids) in views.items():
        cycles,other = key
        pair = len(cycles[0]),len(cycles[other])
        groups.setdefault(pair,[]).append((score,key,labels,face_ids))
    ranked = []
    for rows in groups.values():
        rows.sort(key=lambda row:(row[0],row[1]),reverse=True)
        ranked.extend((rank,*row) for rank,row in enumerate(rows))
    ranked.sort(key=lambda row:(row[0],tuple(-v for v in row[1]),row[2]))
    for _,_,(cycles,other),labels,face_ids in ranked:
        working = FacePatch(cycles,list(range(len(cycles))))
        _,steps,supply = working.build(0,other)
        yield (face_ids[0],face_ids[other]), steps, labels, [face_ids[i] for i in supply]


def evaluate(faces):
    """Require consistent metric completion and test both charts on each rooted panel."""
    with ctx.workprec(120):
        return _evaluate(tuple(tuple(face) for face in faces))


def _evaluate(faces):
    if not faces or any(not 3 <= len(f) <= 11 or len(set(f))!=len(f) for f in faces):
        raise ValueError("expected polygon faces of sizes 3–11")
    if sys.float_info.radix != 2 or sys.float_info.mant_dig != 53:
        return dict(excluded=False,reason="unsupported_float_format",certificate=None)
    base = dict(format=FORMAT,faces_sha256=fingerprint(faces))
    try:
        ds = metric(faces)
        original = {v: set(row) for v, row in ds.items()}
        completion = augment(faces, ds)
    except I.Empty as exc:
        return dict(excluded=True, reason=str(exc),
                    certificate=dict(base, test="completed_metric", contradiction=str(exc)))

    extra = {v:{w:b for w,b in row.items() if w not in original[v]} for v,row in ds.items()}
    patch = FacePatch(faces, list(range(len(faces))))
    count = 0
    for seeds, steps, labels, supply in islice(rooted_hinges(patch), PANEL_LIMIT):
        count += 1
        checked, table, total = distance_checks(steps, labels, extra)
        result = cover("panel", checked, distance_table=table, **BUDGET)
        if result is not None:
            proof = dict(base, test="panel", seed_faces=list(seeds),
                         direct_plan_faces=sorted(supply), completed_distance_checks=total, **result)
            return dict(excluded=True, reason="refined_panel_cover_exhausted",
                        certificate=proof, charts=dict(panel=count), metric_completion=completion)
    return dict(excluded=False, reason="refined_charts_undecided", certificate=None,
                charts=dict(panel=count), metric_completion=completion)


def replay(faces, proof):
    """Reconstruct the winning programs and partitions from the face cycles."""
    if not isinstance(proof,dict) or proof.get("format") != FORMAT:
        return False
    if proof.get("faces_sha256") != fingerprint(faces):
        return False
    result = evaluate(faces)
    return result["excluded"] and result["certificate"] == proof
