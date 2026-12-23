"""Swift Two. A two-hinge interval cover with necessary squared-distance bounds."""
from math import inf
import json
from pathlib import Path
import sys
from time import process_time

HERE = Path(__file__).resolve().parent
TOR = HERE.parent / "tor-1.0"
ONE = HERE.parent / "swift-one-experimental/interval"
sys.path[:0] = list(map(str, (HERE, TOR, ONE)))
import native
import solver
import plans
import distances
import height_field
import kernel_point

if (Path(native.__file__).resolve() != HERE/"native.py" or
        Path(solver.__file__).resolve() != TOR/"solver.py" or solver.search is not native.search):
    raise ImportError("Start Swift Two in its own process")
kernel_point.G._closed_kernel = kernel_point.strict
height_field.install()

def normalize(faces):
    faces = solver.orient_faces([list(f) for f in faces])
    labels = sorted(set().union(*faces))
    numbering = {v:i for i,v in enumerate(labels)}
    return labels, [[numbering[v] for v in f] for f in faces]

def compile_walk(plan, spans, nodes):
    original = plan.program()
    suffix = f"0\n{nodes} {len(spans)}\n" + "".join(
        "%d %d %.17g %.17g\n" % tuple(row) for row in spans)
    return original + suffix

def verify_tree(stats):
    return (stats["cells"] >= 8 and not stats["unresolved"] and not stats["work_limit"]
            and 4 * stats["closed_cells"] == 3 * stats["cells"] + 8)

def solve(faces, *, nodes=3000000, walks=7, offset=0, trace=None):
    if (type(nodes) != int or not 0 <= nodes < 2**64 or
            type(walks) != int or walks<1 or type(offset) != int or offset<0):
        raise ValueError("Invalid search limits")
    labels, oriented = normalize(faces)
    model = solver.Map(oriented)
    spans = distances.bounds(model)
    sequence = plans.choose(model)
    report = dict(schema="swift-two-interval-v1",status="OPEN",k=2,
                  reason="no walk selected", input_labels=labels,unit_edge_length=1,
                  global_search_complete=False,proper_count=None,realizations=[],
                  distance_bounds=spans,attempts=[],certificate={})
    for index,plan in enumerate(sequence[offset:offset+walks],offset):
        if plan.k != 2:
            raise ValueError("Two angular parameters required")
        attempt = dict(index=index,base=plan.fi,seeds=list(plan.seeds),closed=False,node_limit=nodes)
        report["attempts"].append(attempt)
        if trace:
            trace(attempt)
        start = process_time()
        try:
            program = compile_walk(plan,spans,nodes)
            plan.program = lambda program=program: program
            closed,items,proof = solver.Certificate(plan,inf).run()
            stats = proof["coverage"]
            attempt.update(coverage=stats,checks=proof["terminal_checks"])
            if not closed:
                report["reason"] = "walk node limit" if stats["work_limit"] else "unresolved angular cell"
                attempt["reason"] = report["reason"]
                continue
            if not verify_tree(stats) or sum(proof["terminal_checks"].values())!=stats["terminals"]:
                raise ArithmeticError("Incomplete angular cover")
            for i,item in enumerate(items,1):
                item["id"]=i
            proof.update(node_limit=nodes,initial_cells=8)
            attempt["closed"]=True
            report.update(certificate=proof,reason="all branches certified",
                          global_search_complete=True,proper_count=len(items),realizations=items,
                          status="COMPLETE" if items else "EMPTY")
            break
        except (ArithmeticError,solver.Unresolved) as exc:
            attempt["error"]=report["reason"]=str(exc)
        finally:
            attempt["cpu_seconds"]=process_time()-start
            if trace:
                trace(attempt)
    return report


def replay(faces, saved):
    """Regenerate one complete proof. Earlier inconclusive plans do not enter it."""
    if saved.get("status") not in ("COMPLETE","EMPTY") or not saved["global_search_complete"]:
        raise ValueError("Expected a decision with a closed certificate")
    attempt = saved["attempts"][-1]
    if not attempt["closed"]:
        raise ValueError("Missing closing walk")
    fresh = solve(faces,nodes=saved["certificate"]["node_limit"],walks=1,offset=attempt["index"])
    fresh = json.loads(json.dumps(fresh))
    for field in ("schema","status","k","input_labels","unit_edge_length","global_search_complete",
                  "proper_count","realizations","distance_bounds","certificate"):
        if fresh[field]!=saved[field]:
            raise ValueError(f"Replay differs in {field}")
    for field in ("base","seeds","coverage","checks"):
        if attempt[field]!=fresh["attempts"][-1][field]:
            raise ValueError(f"Closing attempt differs in {field}")
    return fresh
