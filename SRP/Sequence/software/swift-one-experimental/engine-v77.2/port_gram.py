"""Exact full local Gram decision, not global body admissibility or a solver.

Only a constant adjacent-pair pivot is used; no square roots or height divisions.
The caller retains the parent when an operation raises TimeoutError/Unresolved.
"""
from copy import deepcopy
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
_loaded=sys.modules.get('port_geometry')
if _loaded is not None and Path(getattr(_loaded,'__file__','')).resolve()!=HERE/'port_geometry.py':
    raise ImportError('Foreign local port geometry')
import port_geometry as G

SCHEMA='exact-full-local-port-gram-v1'


def _selected(exact):
    if (Path(G.__file__).resolve()!=HERE/'port_geometry.py' or type(exact)is not G.Exact
        or exact.binding.get('helper_sha256')!=G._hash(G.__file__)):
        raise ValueError('Changed selected port geometry origin')
    return dict(exact=deepcopy(exact.binding),sources={name:G._hash(HERE/name)
                for name in ('port_gram.py','port_geometry.py')})


def full_star_check(star,values,*,exact,deadline):
    """Decide PSD/rank<=3/distinct rays for one fully specified degree3..5 star.

    Four degree-five minor equalities are a REAL POINT-SET criterion, not a
    claimed determinantal-ideal or nilpotent-preserving presentation. A passed
    check never asserts a global embedding, kernel, or realization count.
    """
    G._due(deadline);binding=_selected(exact)
    k,pairs,budget,known,dots,conflict=G._constraints(star,values,exact,deadline,complete=True)
    result=dict(schema=SCHEMA,binding=binding,star_sha256=G._digest(star),known_port_values=known,
        criterion='full_real_Gram_PSD_rank_at_most_three_and_distinct_neighbors',
        checked_rows=[],violated_row=None,complete=False,excluded=False,passes_local_gram=False,
        geometry_complete=False,realization_counts=None)
    def row(name,relation,value,**metadata):
        G._due(deadline);sign=value.sign()
        passed=(sign==0 if relation=='='else sign>=0 if relation=='>='else sign<0)
        record=dict(name=name,relation=relation,value=value,sign=sign,satisfied=passed,**metadata)
        result['checked_rows'].append(record);G._due(deadline)
        if not passed:
            result.update(violated_row=record,excluded=True,complete=True)
        return passed
    if conflict:
        for i,n in enumerate(star['corner_sizes']):
            pair=tuple(sorted((i,(i+1)%k)));difference=dots[pair]+exact.cosine(2,n)
            if not row('original_adjacent_dot','=',difference,pair=list(pair)):
                return result
        raise ValueError('Unlocated prescribed-dot conflict')
    if len(dots)!=k*(k-1)//2:raise ValueError('Complete local Gram is not represented')
    A=exact.A;gram=tuple(tuple(A(1)if i==j else dots[tuple(sorted((i,j)))]for j in range(k))for i in range(k))
    c=gram[0][1];D=1-c*c
    if D.sign()<=0:raise ValueError('Original adjacent angle lacks positive constant Gram determinant')
    residual=list(range(2,k));K=[]
    for i in residual:
        G._due(deadline);a,b=gram[0][i],gram[1][i];line=[]
        for j in residual:
            G._due(deadline);u,v=gram[0][j],gram[1][j]
            line.append(D*gram[i][j]-a*u-b*v+c*(a*v+b*u))
        K.append(tuple(line))
    K=tuple(K);result.update(gram=gram,pivot=[0,1],constant_pivot_determinant=D,schur_scaled=K)
    for i in range(k-2):
        if not row('schur_diagonal','>=',K[i][i],residual_index=i,ray=i+2):return result
    for i in range(k-2):
        for j in range(i+1,k-2):
            if not row('principal_rank_minor','=',K[i][i]*K[j][j]-K[i][j]*K[i][j],residual_indices=[i,j]):return result
    if k==5 and not row('mixed_rank_minor','=',K[0][0]*K[1][2]-K[0][1]*K[0][2],residual_indices=[0,1,2]):return result
    for i in range(k):
        for j in range(i):
            if not row('distinct_unit_neighbors','<',gram[i][j]-1,rays=[j,i]):return result
    G._due(deadline);result.update(complete=True,passes_local_gram=True)
    return result
