"""Strict convex geometry on a closed, angle-marked T/R/A/Z/P sphere.

A surface is a sequence of (cyclic vertex ids, cyclic angles in degrees).
Face dictionaries with 'vertices' and 'angles' are accepted as well. Every
positive carries exact algebraic coordinates that verify() can replay.
Timeouts and failed witness searches leave the candidate open.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic

RESEARCH = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESEARCH))
from pp_stratum import geometry


def face_records(surface):
    records = []
    for face in surface:
        if isinstance(face, dict):
            vertices, angles = face["vertices"], face["angles"]
        else:
            vertices, angles = face
        vs, w = list(vertices), tuple(angles)
        if w == (60,)*3:
            kind = "T"
        elif w == (108,)*5:
            kind = "P"
        elif w == (90,)*4:
            kind = "R"
        elif len(w) == 4 and sorted(w) == [60, 60, 120, 120]:
            kind = "A" if w[0] == w[2] else "Z"
        else:
            raise ValueError(f"unsupported cyclic face angles {w}")
        if len(vs) != len(w) or len(set(vs)) != len(vs):
            raise ValueError("invalid face vertices")
        if isinstance(face, dict) and face.get("type", kind) != kind:
            raise ValueError("face type and angle word disagree")
        records.append(dict(type=kind, vertices=vs, angles=list(w)))
    if not records:
        raise ValueError("empty surface")
    return records


def verify(surface, coordinates):
    """Return the number of strict outsider-facet inequalities verified."""
    return geometry.verify_realization(face_records(surface), coordinates)

def forced_coordinates(faces):
    """Develop the surface directly when its vertex links determine every crease."""
    h,z3 = geometry._backend()
    from hinge_forced import propagate
    from hinge_lengths import decide as lengths
    stars = h.rings(faces)
    result = propagate(stars)
    if result["state"] == "contradiction":
        where=result["vertex"]
        decision=dict(status="excluded", stage="forced vertex links", vertex=where, reason=result["reason"],
                      forced_vertices=len(result["solved"]),forced_edges=len(result["known"]),
                      cyclic_edges=stars[where][0],cyclic_angles=stars[where][1])
        for key in ("failed_relation","completed_fold_cosines"):
            if key in result:decision[key]=result[key]
        return decision
    if result["state"] != "complete":
        return dict(status="unknown", stage="incomplete forced vertex links")
    # The first facet fixes the coordinate frame. A polygon with a repeated
    # crease value along its rim often keeps the algebraic degrees small.
    def frame_key(face):
        ring = face["vertices"]
        folds = [result["known"][geometry._edge(v,ring[i-1])].sexpr() for i,v in enumerate(ring)]
        return -len(ring), len(set(folds))
    faces = sorted(faces,key=frame_key)
    feasible, record = lengths(faces)
    if not feasible:
        return dict(status="excluded", stage="positive face closure", certificate=record)
    cosines = {f"{a}-{b}":c.sexpr() for (a,b),c in result["known"].items()}
    points = geometry._develop(faces, dict(lengths=record,dihedral_cosines=cosines), h, z3)
    witness = geometry._positive(faces, points, h, z3, "forced folds and verified strict supports")
    witness.update(forced_edges=len(cosines), forced_vertices=len(result["solved"]))
    return witness


def stage(faces, route, limit):
    if route == "forced":
        return forced_coordinates(faces)
    if route in ("fixed", "walk"):
        from fixed_metric import decide as fixed_coordinates
        return fixed_coordinates(faces, geometry, limit, polynomial=(route == "fixed"))
    if route == "distances":
        sys.path.insert(0, str(RESEARCH / "z_core_pilot"))
        from distance_witness import try_witness
        return try_witness(faces) or dict(status="unknown", reason="distance walk did not produce a witness")
    return geometry._stage(faces, route, limit)


def decide(surface, timeout_ms=0):
    """Return realized, excluded or unknown. A zero budget allows an unlimited final decision."""
    if type(timeout_ms) is not int or timeout_ms < 0:
        raise ValueError("timeout_ms must be a nonnegative integer")
    faces = face_records(surface)
    start = monotonic()
    h, _ = geometry._backend()
    stars = h.rings(faces)
    if any(len(s) not in (3,4,5) or sum(s)>=360 or 2*max(s)>=sum(s) for _,s in stars.values()):
        return dict(status="excluded",stage="vertex angles")
    from hinge_z_balance import screen
    obstruction = screen(faces)
    if obstruction:
        return obstruction
    attempts = []
    payload = json.dumps(faces)
    for route, part, cap in (("forced",.95,30000), ("walk",.30,3000),
                             ("hinges", .55, 5000), ("distances",.55,3000),
                             ("fixed",.75,12000), ("coordinates",1,None)):
        left = max(0,timeout_ms-int(1000*(monotonic()-start))) if timeout_ms else None
        if left == 0:
            break
        limit = int(part*left) if left is not None else cap
        if limit is not None:
            limit = max(1,min(limit,cap)) if cap else max(1,limit)
        try:
            proc = subprocess.run([sys.executable,__file__,"--stage",route,"--timeout-ms",str(limit or 0)],
                                  input=payload,capture_output=True,text=True,timeout=limit/1000 if limit else None)
        except subprocess.TimeoutExpired:
            attempts.append(dict(stage=route,reason="wall-clock limit"))
            continue
        if proc.returncode:
            attempts.append(dict(stage=route,reason=proc.stderr.strip()[-500:] or "worker failed"))
            continue
        result = json.loads(proc.stdout)
        if result["status"] != "unknown":
            return result
        attempts.append(result)
    return dict(status="unknown",stage="metric decision open",attempts=attempts)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    action=p.add_mutually_exclusive_group()
    action.add_argument("--stage",choices=("forced","walk","hinges","distances","fixed","coordinates"))
    action.add_argument("--verify",action="store_true",help="replay a saved coordinate witness or forced-link obstruction")
    p.add_argument("--timeout-ms",type=int,default=0)
    args=p.parse_args()
    inp=json.load(sys.stdin)
    def process(obj):
        faces=face_records(obj["faces"] if isinstance(obj,dict) else obj)
        if args.verify:
            decision=obj["decision"]
            if decision["status"]=="realized":
                return dict(status="verified",strict_support_tests=verify(faces,decision["coordinates"]))
            if decision["stage"]!="forced vertex links":
                raise ValueError("a coordinate witness or a forced vertex-link exclusion is required")
            redone=forced_coordinates(faces)
            if json.loads(json.dumps(redone))!=decision:
                raise ValueError("failed to reproduce the recorded forced vertex-link exclusion")
            return dict(status="verified",stage=redone["stage"],vertex=redone["vertex"])
        return stage(faces,args.stage,args.timeout_ms) if args.stage else decide(faces,args.timeout_ms)
    if isinstance(inp,dict) and ("surfaces" in inp or "maps" in inp):
        records=inp["surfaces"] if "surfaces" in inp else inp["maps"]
        rows=[dict(id=row["id"],faces=row["faces"],decision=process(row)) for row in records]
        result=dict(surfaces=rows)
    else:result=process(inp)
    print(json.dumps(result))
