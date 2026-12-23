"""Exhaust a pinned continuation whose remaining folds use at most one signed height."""
from time import monotonic
from flint import ctx,fmpq_poly
from exact import algebraic_value,z
from field_pose import PoseField
from continue_folds import make_program

class Invalid(Exception):pass
class Radical(Exception):pass


def enumerate_last_height(faces,edges,pins,deadline=None):
    tangents={tuple(sorted((a,b))):t for a,b,t in pins}
    if any(tuple(sorted(e)) not in tangents for e in edges):return None
    model,stages,radicals,signs=make_program(faces,edges,pins)
    if len(model.known)!=sum(map(len,faces))//2 or len(radicals)>1:return None
    def evaluate(K,h):
        inputs={f'seed{i}':K.values[tangents[tuple(sorted(e))]] for i,e in enumerate(edges)}
        for j,(a,b,t) in enumerate(pins):
            inputs[f'pc{j}'],inputs[f'ps{j}']=K.fold(t)
        for n,(c,s) in K.trig.items():
            inputs[f'corner_{n}']=K.clean(s*K.inv(K.one-c))
        values=[]
        for stop,assertions,_,known in stages:
            if deadline and monotonic()>deadline:raise TimeoutError
            for i in range(len(values),stop):
                if i in radicals:
                    slot,r=radicals[i]
                    if h is None:raise Radical(values[r])
                    values[slot]=h
                op,*args=model.c.nodes[i]
                if op=='var':v=inputs.get(args[0])
                elif op=='int':v=fmpq_poly([args[0]])
                else:
                    a,b=(values[j] for j in args)
                    if op=='+':v=a+b
                    elif op=='-':v=a-b
                    elif op=='*':v=K.clean(a*b)
                    else:v=K.clean(a*K.inv(b))
                values.append(v)
            for op,a,b in assertions:
                if op=='=' and values[a]!=values[b]:raise Invalid('closure')
                if op=='>' and K.sign(values[a]-values[b])<=0:raise Invalid('strict_guard')
        return {edge:(values[c],values[s]) for edge,(c,s) in model.known.items()}

    with ctx.workprec(256):
        K=PoseField(faces,pins,deadline=deadline)
        try:
            ready=evaluate(K,None)
            heights=[None]
        except Invalid as why:return [],[dict(status='inconsistent',reason=str(why))]
        except Radical as need:
            r=need.args[0]
            if K.sign(r)<0:return [],[dict(status='inconsistent',reason='negative_height')]
            value=z.simplify(z.Sqrt(algebraic_value(K.expr(r))))
            K=PoseField(faces,pins,[value],deadline)
            h=K.values[value.sexpr()]
            heights=[h,-h] if h else [h]
            ready=None
        items=[];logs=[];pose_folds=set()
        for word,h in enumerate(heights):
            try:folds=ready if ready is not None else evaluate(K,h)
            except Invalid as why:
                logs.append(dict(word=word,status='inconsistent',reason=str(why)))
                continue
            key=tuple(tuple(map(str,v.coeffs())) for e in sorted(folds) for v in folds[e])
            if key in pose_folds:
                logs.append(dict(word=word,status='already_developed'));continue
            pose_folds.add(key)
            status,item,why=K.pose(faces,folds,deadline)
            logs.append(dict(word=word,status=status,**why))
            if status=='undecided':return None
            if item:items.append(item)
        return items,logs
