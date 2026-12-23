"""Conservative interval screening of a seed rectangle by propagating its folds."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys
from time import monotonic

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'planner'))
from plan import PairFolds, alternating, topology, forbidden_pairs, restrictions


class Incompatible(Exception):
    pass


class Unresolved(Exception):
    pass


def make_program(faces,edges,pins):
    faces,stars,_=topology(faces)
    edges=[tuple(sorted(e)) for e in edges]
    model=PairFolds(faces,edges)
    for i,(a,b,t) in enumerate(pins):
        e=tuple(sorted((a,b)))
        model.known[e]=(model.c.var(f'pc{i}'),model.c.var(f'ps{i}'))
    stages=[]
    remaining=set(stars)
    caps,_,forced=restrictions(faces,stars)
    pairs=forbidden_pairs(faces,stars)
    while remaining:
        choices=[]
        for v in remaining:
            missing=sum(tuple(sorted((v,a))) not in model.known for a,_,_ in stars[v])
            if missing<=3:
                contact=alternating(faces,stars[v]) and missing<len(stars[v])
                choices.append((int(missing==3 and not contact),missing,v,contact))
        if not choices:break
        _,_,v,contact=min(choices)
        remaining.remove(v)
        first=len(model.c.assertions)
        previous=len(model.lift_inputs)
        if contact:model.contact(faces,v,stars[v])
        else:model.vertex(faces,v,stars[v])
        stages.append((len(model.c.nodes),model.c.assertions[first:],len(model.lift_inputs)>previous,
                       dict(model.known)))
    height_names={h['name'] for h in model.lift_inputs}
    radicals={}
    for op,a,b in model.c.assertions:
        node=model.c.nodes[a]
        if op=='=' and node[0]=='*' and node[1]==node[2]:
            gate=model.c.nodes[node[1]]
            if gate[0]=='var' and gate[1] in height_names:radicals[a]=(node[1],b)
    if len(radicals)!=len(height_names):
        raise ValueError('Could not locate triangular height equations')
    return model,stages,radicals,(caps,forced,pairs,stars)


def allowed_polarity(values,known,signs,orientation):
    caps,forced,pairs,stars=signs
    nonconvex={e for e,(_,s) in known.items() if orientation*values[s]<=0}
    if nonconvex & forced:return False
    if any(a in nonconvex and b in nonconvex for a,b in pairs):return False
    return all(sum(tuple(sorted((v,a))) in nonconvex for a,_,_ in star)<=caps[v]
               for v,star in stars.items())


def eval_stage(nodes,radicals,values,stop,height_sign,inputs):
    for i in range(len(values),stop):
        op,*args=nodes[i]
        if i in radicals:
            slot,r=radicals[i]
            rad=values[r]
            if rad<0:raise Incompatible('negative_height')
            if rad>=0:h=rad.sqrt()
            else:h=arb(0).union(rad.upper().sqrt())
            values[slot]=height_sign*h
        if op=='int':value=arb(args[0])
        elif op=='var':value=inputs.get(args[0])
        else:
            a,b=(values[k] for k in args)
            if a is None or b is None:raise Unresolved('height_order')
            if op=='+':value=a+b
            elif op=='-':value=a-b
            elif op=='*':value=a*b
            elif op=='/':
                if not abs(b)>0:raise Unresolved('denominator')
                value=a/b
            else:raise ValueError('Unknown arithmetic gate')
        values.append(value)
        if value is not None and not value.is_finite():raise Unresolved('nonfinite')


def screen(program,box,deadline,limit,pin_inputs):
    model,stages,radicals,signs=program
    if any(x is None for interval in box for x in interval):
        return dict(excluded=False,status='unbounded_seed')
    def rational(s):
        q=Fraction(s);return arb(q.numerator)/q.denominator
    inputs={f'seed{i}':rational(lo).union(rational(hi)) for i,(lo,hi) in enumerate(box)}
    inputs.update(pin_inputs)
    inputs.update({name:1/(arb.pi()/int(name.split('_')[1])).tan()
                   for name in model.c.inputs if name.startswith('corner_')})
    visited=0;failed=Counter()
    def extend(k,values):
        nonlocal visited
        if k==len(stages):raise Unresolved('surviving_fold_continuation')
        stop,assertions,lift,known=stages[k]
        for height_sign in ((1,-1) if lift else (1,)):
            visited+=1
            if visited>limit:raise Unresolved('branch_limit')
            if deadline and monotonic()>deadline:raise Unresolved('time_limit')
            vs=values.copy()
            try:
                eval_stage(model.c.nodes,radicals,vs,stop,height_sign,inputs)
                for op,a,b in assertions:
                    if op=='=' and not (vs[a]-vs[b]).contains(0):raise Incompatible('closure')
                    if op=='>' and vs[a]<=vs[b]:raise Incompatible('strict_guard')
                if not any(allowed_polarity(vs,known,signs,sign) for sign in (1,-1)):
                    raise Incompatible('exposed_link')
            except Incompatible as exc:
                failed[str(exc)]+=1;continue
            extend(k+1,vs)
    try:
        extend(0,[])
    except Unresolved as exc:
        return dict(excluded=False,status=str(exc),branches_visited=visited,pruned=failed)
    return dict(excluded=True,status='all_continuations_contradict',branches_visited=visited,pruned=failed)


def precheck(faces,edges,boxes,deadline=None,limit=4096,pins=()):
    began=monotonic()
    program=make_program(faces,edges,pins)
    with ctx.workprec(160):
        if not pins:
            rows=[screen(program,box,deadline,limit,{}) for box in boxes]
        else:
            sys.path.insert(0,str(HERE.parent))
            from exact_pair import exact_bounds
            from exact import algebraic_value
            def bounds(s):
                return tuple(Fraction(x) for x in exact_bounds(algebraic_value(s)))
            pin_ranges=[bounds(t) for a,b,t in pins]
            def ball(q):return arb(q.numerator)/q.denominator
            def one_sign(box,sign):
                inputs={}
                for j,((a,b,t),(lo,hi)) in enumerate(zip(pins,pin_ranges)):
                    if sign<0:lo,hi=-hi,-lo
                    for e,iv in zip(edges,box):
                        if set(e)!={a,b}:continue
                        if (iv[0] is not None and hi<Fraction(iv[0])
                            or iv[1] is not None and lo>Fraction(iv[1])):
                            return dict(excluded=True,status='pinned_seed_outside_rectangle')
                    q=ball(lo).union(ball(hi));sq=q*q
                    inputs[f'pc{j}']=(1-sq)/(1+sq)
                    inputs[f'ps{j}']=2*q/(1+sq)
                return screen(program,box,deadline,limit,inputs)
            rows=[]
            for box in boxes:
                branches=[one_sign(box,p) for p in (1,-1)]
                rows.append(dict(excluded=all(r['excluded'] for r in branches),orientations=branches))
    return dict(excluded_indices=[i for i,row in enumerate(rows) if row['excluded']],
                regions=rows,compiled_stars=len(program[1]),seconds=monotonic()-began)
