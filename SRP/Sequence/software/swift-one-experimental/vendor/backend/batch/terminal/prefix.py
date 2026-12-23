"""Transfer a known fold pair between sign sheets only on a common injective prefix."""
from types import SimpleNamespace

from flint import arb, ctx
from uniqueness import Empty, Open, evaluation


def shared_fold_pair(rec, hull, sign_a, sign_b):
    """Return evidence of shared fold parameters or None; this does not transfer admissibility.

    The caller has bound both the compiled program and the hull to the same run.
    At any zero on either sheet the same two prefix residuals vanish. Their
    interval Jacobian bounds the segment-averaged Jacobian between any two
    folds in the convex hull. If its determinant excludes zero, the folds coincide.
    """
    try:
        return _prefix_proof(rec,hull,tuple(sign_a),tuple(sign_b))
    except (Open, Empty, ArithmeticError, IndexError, KeyError, TypeError, ValueError):
        return None


def _prefix_proof(rec,hull,a,b):
    lifts = {spec[5]:stage for stage,(spec,_,_,_) in enumerate(rec.moves) if spec[0]==4}
    if (set(lifts)!=set(range(len(lifts))) or len(lifts)!=len(a) or len(a)!=len(b)
            or any(s not in (-1,1) for s in (*a,*b))):
        return None
    recorded = [next((q for q in hull['decisions'] if tuple(q['signs'])==sign),None) for sign in (a,b)]
    if any(r is None or r['status']!='at_most_one' for r in recorded):return None
    if recorded[0]['pairs']!=recorded[1]['pairs'] or len(recorded[0]['pairs'])!=2:return None
    pair, other = [tuple(sorted(p)) for p in recorded[0]['pairs']]
    if pair==other:return None
    occurrences={pair:[],other:[]}
    for stage,(_,_,_,bars) in enumerate(rec.moves):
        for u,v,_ in bars:
            key=tuple(sorted((u,v)))
            if key in occurrences:occurrences[key].append(stage)
    if any(len(v)!=1 for v in occurrences.values()):return None
    last=max(v[0] for v in occurrences.values())
    mismatch=min((stage for h,stage in lifts.items() if a[h]!=b[h]),default=len(rec.moves))
    if last>=mismatch:return None

    depth=hull['depth'];lo=hull['indices'];hi=hull['upper_indices'];chart=hull['chart']
    if (not 0<=depth<=28 or len(lo)!=len(hi) or len(lo)!=2 or len(chart)!=2
            or any(c not in (0,1) for c in chart)
            or any(not 0<=i<=j<1<<depth for i,j in zip(lo,hi))):return None
    program=rec if hasattr(rec,'vertices') else SimpleNamespace(moves=rec.moves,vertices=len(rec.ids))
    with ctx.workprec(192):
        bounds=[(arb(2*i)/(1<<depth)-1,arb(2*(j+1))/(1<<depth)-1) for i,j in zip(lo,hi)]
        tests=[evaluation(program,chart,bounds,word) for word in (a,b)]
        for result,reference in zip(tests,recorded):
            if (result['status']!='at_most_one' or list(map(list,result['pairs']))!=list(map(list,reference['pairs']))
                    or result['jacobian']!=reference['jacobian']
                    or result['determinant']!=reference['determinant']):return None
            det=arb(result['determinant'])
            if not det.is_finite() or det.contains(0):return None
            # Both programs must be defined and smooth through the two bars
            # everywhere on the entire convex rectangle.
            pivots={h:(arb(D),arb(delta)) for h,D,delta in result['pivots']}
            if any(not(pivots[h][0]>0 and pivots[h][1]>0) for h,i in lifts.items() if i<=last):return None
            if any(not arb(D)>0 for i,D in result['contact_denominators'] if i<=last):return None
        if tests[0]['jacobian']!=tests[1]['jacobian']:return None
    return dict(status='same injective closure prefix',pairs=[list(pair),list(other)],bar_stages=[occurrences[pair][0],occurrences[other][0]],
                first_differing_lift_stage=mismatch if mismatch<len(rec.moves) else None,
                chart=chart,depth=depth,indices=lo,upper_indices=hi,signs=[list(a),list(b)],
                jacobian=tests[0]['jacobian'],determinant=tests[0]['determinant'])
