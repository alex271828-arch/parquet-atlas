"""Prioritize unused chord equations by dependencies on folds and signed heights."""
from itertools import combinations


def candidates(model):
    heights={h['node']:h for h in model['heights']}
    deps=[]
    for i,(op,*args) in enumerate(model['nodes']):
        if i in heights:
            dep=deps[heights[i]['radicand']]|{i}
        elif op in ('seedcos','seedsin'):
            dep={-1-args[0]}
        elif op in ('int','var'):
            dep=set()
        else:
            dep=deps[args[0]]|deps[args[1]]
        deps.append(dep)
    rows=[]
    for row in model['closures']:
        if row['kind'] in ('fourth_neighbor','joining_distance'):
            lhs,rhs=(row['norm'],0) if 'norm' in row else (row['lhs'],row['rhs'])
            rows.append((row,lhs,rhs,deps[lhs]|deps[rhs]))
    return rows


def shortest(model):
    folds=len(model['seed_edges'])
    if folds not in (1,2):
        return None
    possible=[]
    for group in combinations(candidates(model),folds):
        combined=set.union(*(g[3] for g in group))
        if any(-1-i not in combined for i in range(folds)):
            continue
        score=(sum(x>=0 for x in combined),max(r['step'] for r,*_ in group),
               tuple(r['edge'] for r,*_ in group))
        possible.append((score,group))
    if not possible:
        return None
    _,group=min(possible,key=lambda v:v[0])
    ids={h['node']:h['vertex'] for h in model['heights']}
    return dict(conditions=[dict(pair=r['edge'],kind=r['kind'],comparison_gates=[lhs,rhs],
                    fold_indices=sorted(-1-i for i in supports if i<0),
                    height_vertices=sorted(ids[i] for i in supports if i>=0),
                    original_chord_gates=[r['lhs'],r['rhs']]) for r,lhs,rhs,supports in group],
                criterion='Fewest distinct signed heights among conditions involving all folds',
                independence_proved=False)
