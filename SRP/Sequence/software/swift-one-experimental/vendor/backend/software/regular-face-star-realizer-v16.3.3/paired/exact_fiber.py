"""Finish surviving regular signed fold fibers with exact, closed-kernel body tests."""
from time import monotonic
import json


def restrict_to_boxes(solver,seeds,pending,z):
    """A finite half-angle t is s/(1+c); retain the actual joint boxes."""
    arms=[]
    for box in pending:
        intervals=box['intervals']
        if len(intervals)!=len(seeds):
            raise ValueError('Fold box dimension does not match its seeds')
        rows=[]
        for (c,s),(lo,hi) in zip(seeds,intervals):
            denominator=1+c
            rows.extend((denominator>0,z.RealVal(lo)*denominator<=s,
                         s<=z.RealVal(hi)*denominator))
        arms.append(z.And(*rows))
    solver.add(z.Or(*arms))


def saved_items(out):
    checkpoint=out/'exact-survivors.json'
    return json.loads(checkpoint.read_text()) if checkpoint.is_file() else []


def solve_remaining(faces,model,pending,deadline,out):
    from roots import equation_solver, exact_model_values, validate_metric
    from exact import algebraic_value, atomic_json, z
    from universal_exact.model import orient
    from star_geometry.closed_kernel import ClosedStar
    checkpoint=out/'exact-survivors.json'
    items=saved_items(out)
    try:
        solver,seeds,points=equation_solver(model,deadline)
    except TimeoutError:
        return items,False,'time allowance during fold-model compilation'

    restrict_to_boxes(solver,seeds,pending,z)
    faces=orient(faces)
    # Either global orientation is possible in the construction's seed gauge.
    stars=[ClosedStar(cycles,points) for cycles in (faces,[f[::-1] for f in faces])]
    solver.add(z.Or(*[z.And(*star.constraints) for star in stars]))
    pairs=[(v,w) for i,v in enumerate(sorted(points)) for w in sorted(points)[:i]]
    distances=[sum((x-y)**2 for x,y in zip(points[v],points[w])) for v,w in pairs]
    def block(coords):
        values=[sum((x-y)**2 for x,y in zip(coords[v],coords[w])) for v,w in pairs]
        solver.add(z.Or(*[d!=z.simplify(value) for d,value in zip(distances,values)]))
    for item in items:
        block({v:[algebraic_value(x) for x in item['coordinates_exact'][str(v)]] for v in points})
    while not deadline or monotonic()<deadline:
        if deadline:solver.set(timeout=max(1,int(1000*(deadline-monotonic()))))
        verdict=solver.check()
        if verdict==z.unsat:return items,True,'all remaining star-shaped fold fibers exhausted'
        if verdict!=z.sat:return items,False,solver.reason_unknown()
        sample=solver.model()
        pose={v:exact_model_values(sample,p) for v,p in points.items()}
        validate_metric(pose,faces)
        star=next(s for s in stars if all(z.is_true(z.simplify(sample.eval(q,model_completion=True))) for q in s.constraints))
        items.append(dict(coordinates_exact={str(v):[x.sexpr() for x in p] for v,p in pose.items()},
                          geometry=star.evidence(sample),admissibility='properly embedded, nonempty closed visibility kernel'))
        atomic_json(checkpoint,items)
        block(pose)
    return items,False,'time allowance reached while testing fold fibers'
