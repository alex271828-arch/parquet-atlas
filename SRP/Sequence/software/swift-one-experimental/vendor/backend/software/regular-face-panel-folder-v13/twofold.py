"""Prove a finite two-fold grid using necessary closures supported on a single fold apiece."""
import argparse
import json
import math
from pathlib import Path
from time import monotonic

from univariate import model_digest,reduce_seeds


def axis_candidates(model):
    """Use numerical values to prioritize only. A proved grid uses exact polynomial gcds."""
    nodes = model['nodes']
    dependencies = []
    samples = [[],[]]
    trial_angles = [(.173,.731),(-1.032,.417)]
    for op,*args in nodes:
        if op=='var':
            corner = args[0].startswith('corner_')
            mask = 0 if corner else 4
        elif op in ('seedcos','seedsin'):
            mask = 1<<args[0]
        elif op=='int':
            mask = 0
        else:
            mask = dependencies[args[0]]|dependencies[args[1]]
        dependencies.append(mask)
        for values,angles in zip(samples,trial_angles):
            if mask & 4:
                values.append(math.nan)
                continue
            if op=='int': value=args[0]
            elif op=='var': value=1/math.tan(math.pi/int(args[0][7:]))
            elif op=='seedcos': value=math.cos(angles[args[0]])
            elif op=='seedsin': value=math.sin(angles[args[0]])
            else:
                a,b = [values[i] for i in args]
                if op=='+': value=a+b
                elif op=='-': value=a-b
                elif op=='*': value=a*b
                else: value=a/b if b else math.nan
            values.append(value)
    axes=[[],[]]
    mixed=[]
    zero=next(i for i,row in enumerate(nodes) if tuple(row)==('int',0))
    for row in model['closures']:
        terms = [(row['lhs'],row['rhs'],'distance')]
        if 'norm' in row:
            terms.append((row['norm'],zero,'fourth_neighbor_norm'))
        for a,b,kind in terms:
            mask = dependencies[a]|dependencies[b]
            if mask not in (1,2,3):
                continue
            # Skipping a real condition merely weakens this optional accelerator.
            if not any(abs(v[a]-v[b])>1.e-8*max(1,abs(v[a]),abs(v[b])) for v in samples):
                continue
            record=dict(step=row['step'],edge=row['edge'],face=row['face'],kind=kind,lhs=a,rhs=b)
            if mask==3: mixed.append(record)
            else: axes[mask-1].append(record)
    return axes,mixed


def axis_model(model,rows,k):
    """Slice the DAG to the necessary rows. Refuse to substitute for the other coordinate."""
    original=model['nodes']
    live=set()
    stack=[r[g] for r in rows for g in ('lhs','rhs')]
    while stack:
        i=stack.pop()
        if i in live:continue
        live.add(i)
        op,*args=original[i]
        if op in ('+','-','*','/'):
            stack.extend(args)
        elif op in ('seedcos','seedsin') and args[0]!=k:
            raise ValueError('Dependent closure cannot be projected by axis slicing')
        elif op=='var' and not args[0].startswith('corner_'):
            raise ValueError('Uneliminated height in axis restriction')
    ids={g:i for i,g in enumerate(sorted(live))}
    nodes=[]
    for i in sorted(live):
        op,*args=original[i]
        if op in ('seedcos','seedsin'):nodes.append([op,0])
        elif op in ('int','var'):nodes.append([op,*args])
        else:nodes.append([op,*[ids[j] for j in args]])
    closures=[dict(r,lhs=ids[r['lhs']],rhs=ids[r['rhs']]) for r in rows]
    return dict(nodes=nodes,closures=closures,corner_constants=model['corner_constants'],
                faces_sha256=model['faces_sha256'],seed_edges=[model['seed_edges'][k]])


def reduce_grid(model,out,seconds=0):
    """Return both exact axis covers or explicitly decline the finite grid."""
    start=monotonic()
    if not math.isfinite(seconds) or seconds<0:raise ValueError('Time limit must be finite and nonnegative')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    result=dict(schema='srp-panel-two-fold-grid-v13',faces_sha256=model['faces_sha256'],
                model_sha256=model_digest(model),status='open',independent_certificate_replay=False)
    if len(model['seed_edges'])!=2:
        result['reason']='requires two folds'
    else:
        rows,mixed=axis_candidates(model)
        result['candidate_rows']=[len(q) for q in rows]
        result['candidate_mixed_rows']=len(mixed)
        if not all(rows):
            result['reason']='insufficient single-axis rows in this schedule'
        else:
            axes=[]
            for i in range(2):
                budget=max(0,seconds-(monotonic()-start)) if seconds else 0
                if seconds and not budget:break
                sub=axis_model(model,rows[i],i)
                axis=reduce_seeds(sub,out/f'axis-{i}',budget)
                axes.append(axis)
            result['axes']=axes
            if len(axes)==2 and all(a['status']=='finite' for a in axes):
                result['status']='finite'
                result['maximum_candidate_pairs']=math.prod(len(a['roots'])+int(a['infinity_possible']) for a in axes)
                result['reason']='independent necessary circle restrictions on both axes'
            else:
                result['reason']='exact projection of both axes was not completed'
    result['seconds']=monotonic()-start
    (out/'grid.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--model',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=0)
    a=p.parse_args()
    r=reduce_grid(json.loads(a.model.read_text()),a.out,a.seconds)
    print(json.dumps({k:v for k,v in r.items() if k!='axes'},indent=2))
