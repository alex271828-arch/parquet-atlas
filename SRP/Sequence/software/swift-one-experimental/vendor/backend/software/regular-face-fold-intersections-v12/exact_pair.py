"""Enumerate the projection of a guarded fold pair by exact real algebra.

Useful on small circuits, including tangencies and flat signed heights. A blocked
point excludes every auxiliary lift over that point; assembly recovers all bodies.
"""
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent/'regular-face-enumerator-v8'))
from runtime import load_z3
z = load_z3()
from universal_exact.model import turn


def save(path, data):
    temp = path.with_suffix('.new')
    temp.write_text(json.dumps(data, indent=2)+'\n')
    temp.replace(path)


def exact_bounds(value):
    if z.is_rational_value(value):
        return [str(value.as_fraction())]*2
    if not isinstance(value, z.AlgebraicNumRef):
        raise ArithmeticError('Expected an exact real algebraic coordinate')
    def bound(get):
        rational=z.RatNumRef(get(value.ctx_ref(),value.as_ast(),30),value.ctx)
        return str(rational.as_fraction())
    return [bound(z.Z3_get_algebraic_number_lower),bound(z.Z3_get_algebraic_number_upper)]


def build(pair):
    solver = z.Tactic('qfnra-nlsat').solver()
    seeds = z.Reals('fold_u fold_v')
    values = {}
    variables = {}
    def visit(i):
        if i in values:
            return values[i]
        op, *args = pair['nodes'][i]
        if op == 'int':
            v = z.RealVal(args[0])
        elif op == 'var':
            key = args[0]
            v = variables.setdefault(key,z.Real(key))
            if key.startswith('corner_'):
                equations = []
                u = turn(int(key[7:]), equations)
                # The unique positive cot(pi/n) in the intended real embedding.
                solver.add(*equations, v>0, (2-u)*v*v==2+u)
        elif op in ('seedcos','seedsin'):
            t = seeds[args[0]]
            v = z.Real('seed_gate_'+str(i))
            solver.add(v*(1+t*t) == (1-t*t if op=='seedcos' else 2*t))
        else:
            a,b = [visit(j) for j in args]
            if op=='/':
                v=z.Real('quotient_'+str(i))
                solver.add(b!=0, v*b==a)
            elif op=='+': v=a+b
            elif op=='-': v=a-b
            elif op=='*': v=a*b
            else:raise ValueError('Unknown fold gate '+op)
        values[i]=z.simplify(v)
        return values[i]
    for i,forced in enumerate(pair['seed_forced_convex']):
        if forced:
            solver.add(seeds[i]>0)
    for a,b in pair['residuals']+pair['additional_equalities']:
        solver.add(visit(a)==visit(b))
    for item in pair['lift_inputs']:
        h=visit(item['node'])
        solver.add(h*h==visit(item['radicand']))
    for g in pair['positive_nodes']:
        solver.add(visit(g)>0)
    return solver,seeds


def search(pair,out,*,seconds=0,point_limit=128):
    start=monotonic()
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    path=out/'result.json'
    # Compile times are measurements and do not change mathematical content.
    binding=sha256((Path(__file__).read_text()+json.dumps(
        {k:v for k,v in pair.items() if k!='seconds'},sort_keys=True)).encode()).hexdigest()
    state=(json.loads(path.read_text()) if path.exists() else
           dict(binding=binding,faces_sha256=pair['faces_sha256'],labels=pair['labels'],
                seed_edges=pair['seed_edges'],complete=False,roots=[],
                method='exact_real_projection',independent_certificate_replay=False))
    if state['binding']!=binding:raise ValueError('Exact pair checkpoint changed')
    if state['complete']:return state
    solver,seeds=build(pair)
    def block(point):
        # Parse root-obj in the same Z3 context and preserve the joint seed point.
        names=['fold_u','fold_v']
        decls=dict(zip(names,seeds))
        expr='(assert (or '+ ' '.join(f'(distinct {n} {v})' for n,v in zip(names,point))+'))'
        solver.add(z.parse_smt2_string(expr,decls=decls))
    for r in state['roots']:block(r['exact_seed'])
    def finish(reason):
        state.update(stop_reason=reason,root_enclosures=len(state['roots']),
                     unique_seed_count=(len(state['roots']) if state['complete'] else None),
                     cumulative_seconds=previous+monotonic()-start)
        save(path,state)
        return state
    previous=state.get('cumulative_seconds',0.)
    while len(state['roots'])<point_limit:
        remaining=seconds-(monotonic()-start)
        if seconds and remaining<=0:return finish('time_limit')
        solver.set(timeout=max(1,int(remaining*1000)) if seconds else 0)
        (out/'current.smt2').write_text(solver.to_smt2())
        answer=solver.check()
        if answer==z.unsat:
            state['complete']=True
            return finish('projection_exhausted')
        if answer!=z.sat:return finish(solver.reason_unknown())
        model=solver.model()
        point=[model.eval(q,model_completion=True) for q in seeds]
        record=dict(exact_seed=[q.sexpr() for q in point],seed_intervals=[exact_bounds(q) for q in point])
        if any(r['exact_seed']==record['exact_seed'] for r in state['roots']):
            raise ArithmeticError('Projected blocking returned the same seed')
        state['roots'].append(record)
        block(record['exact_seed'])
        finish('searching')
    return finish('point_limit')
