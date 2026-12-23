"""Whole-body representative search in exact real arithmetic."""
import json
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys
from time import monotonic

OUT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(OUT/'regular-face-enumerator-v8'))
from exact import algebraic_value, atomic_json, z
from universal_exact.model import Problem
from star_geometry.closed_kernel import ClosedStar, SCOPE


# This v9 constructor uses exact affine/quadratic row reduction; geometry
# is kept separate. Fall back to independent cyclotomic roots if SymPy
# cannot form the common real number field (as in the inherited v12 builder).
def metric_problem(faces):
    module_dir=str(OUT/'regular-face-enumerator-v9')
    if module_dir not in sys.path:sys.path.insert(0,module_dir)
    from affine_reduction import ReducedProblem
    from sympy.polys.polyerrors import CoercionFailed, IsomorphismFailed, NotAlgebraic, PolynomialError
    try:
        return ReducedProblem(faces,positive_defect=False)
    except (CoercionFailed,IsomorphismFailed,NotAlgebraic,PolynomialError,NotImplementedError):
        return Problem(faces,positive_defect=False)

def compare(a,b):
    if z.is_true(z.simplify(a==b)):return 0
    if z.is_true(z.simplify(a>b)):return 1
    if z.is_true(z.simplify(a<b)):return -1
    raise ArithmeticError('Unresolved algebraic distance comparison')


def squared(p,q):
    return sum((a-b)**2 for a,b in zip(p,q))


def metric(item):
    coords=item['coordinates_exact']
    points=[[algebraic_value(v) for v in coords[str(i)]] for i in range(len(coords))]
    n=len(points);rows=[[z.RealVal(0)]*n for _ in range(n)]
    for i,j in combinations(range(n),2):
        rows[i][j]=rows[j][i]=z.simplify(squared(points[i],points[j]))
    return tuple(map(tuple,rows))


def enumerate_representatives(faces,action,rule,out,seconds=0):
    """Block full labeled metrics, never witnesses or rounded coordinates."""
    out.mkdir(parents=True,exist_ok=True)
    state_file=out/'state.json'
    state=json.loads(state_file.read_text()) if state_file.exists() else dict(
        scope=SCOPE,faces=faces,rule=rule,representatives=[],complete=False)
    if state.get('scope')!=SCOPE or state['faces']!=faces or state['rule']!=rule:
        raise ValueError('Cartesian checkpoint belongs to a different input or rule')
    items=state['representatives']
    if state['complete']:return True,items,'representative metrics exhausted'
    deadline=monotonic()+seconds if seconds else None
    state.pop('open_reason',None)
    state['phase']='building whole-body equations'
    atomic_json(state_file,state)
    problem=metric_problem(faces)
    reduction=getattr(problem,'reduction',None)
    if reduction and reduction['inconsistent']:
        if items:raise ArithmeticError('Metric contradiction conflicts with saved representatives')
        state.update(complete=True,phase='complete',metric_contradiction=reduction['reason'])
        atomic_json(state_file,state)
        return True,items,'metric equations inconsistent'
    state['metric_model']='affine reduction' if reduction else 'Cartesian face equations'
    star=ClosedStar(problem.faces,problem.points)
    solver=z.Tactic('qfnra-nlsat').solver()
    solver.add(*problem.metric,*star.constraints)
    @lru_cache(None)
    def distance(i,j):
        return z.simplify(squared(problem.points[i],problem.points[j]))
    if rule:
        threshold=distance(*rule['pair'])
        solver.add(*[threshold>=distance(*pair) for pair in rule['orbit']])

    # Regular-face chords are identical on every feasible metric.
    prescribed={tuple(sorted(p)) for f in faces for p in combinations(f,2)}
    free_pairs=[p for p in combinations(action.labels,2) if p not in prescribed]
    def block_orbit(D):
        for _,image in action.restore(D,compare=compare):
            solver.add(z.Or(*[distance(i,j)!=image[i][j] for i,j in free_pairs]))

    for item in items:block_orbit(metric(item))
    state['phase']='solving whole-body equations'
    atomic_json(state_file,state)
    while deadline is None or monotonic()<deadline:
        if deadline:solver.set(timeout=max(1,int((deadline-monotonic())*1000)))
        answer=solver.check()
        if answer==z.unknown:
            state['open_reason']=solver.reason_unknown()
            break
        if answer==z.unsat:
            state['complete']=True
            state['phase']='complete'
            state.pop('open_reason',None)
            atomic_json(state_file,state)
            return True,items,'representative metrics exhausted'
        model=solver.model()
        P={i:[z.simplify(model.eval(x,model_completion=True)) for x in v] for i,v in problem.points.items()}
        if not all(z.is_true(z.simplify(model.eval(c,model_completion=True))) for c in problem.metric):
            raise ArithmeticError('Exact model failed its metric equations')
        witness=star.evidence(model)
        item=dict(coordinates_exact={str(i):[x.sexpr() for x in v] for i,v in P.items()},
                  admissibility='exact regular metric, proper embedding and nonempty closed visibility kernel',
                  geometry=witness)
        D=metric(item)
        if rule and not action.maximal(D,rule['pair'],compare=compare):
            raise ArithmeticError('Solver returned a nonrepresentative metric')
        items.append(item)
        atomic_json(state_file,state)
        block_orbit(D)
    state['phase']='open'
    state.setdefault('open_reason','time allowance')
    atomic_json(state_file,state)
    return False,items,state['open_reason']
