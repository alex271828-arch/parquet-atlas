"""Exact coefficient-field row operations only; no polynomial ideal solver."""
from sympy.polys.matrices import DomainMatrix


def rowspace(polynomials,field):
    """An equivalent constant span, with nonlinear columns before affine ones.

    Every row operation is invertible over the supplied exact field. Zero rows
    alone are discarded. No coefficient depending on geometric variables is
    inverted; original ideal and singular fibers are unchanged.
    """
    if not field.is_Field or not field.is_Exact:raise ValueError('Exact field required')
    columns=sorted({m for p in polynomials for m in p},key=lambda m:(sum(m)>1,sum(m),m),reverse=True)
    if not columns:return dict(columns=[],rows=[],pivots=[],affine=[])
    matrix=DomainMatrix([[p.get(m,field.zero)for m in columns]for p in polynomials],
                       (len(polynomials),len(columns)),field)
    reduced,pivots=matrix.rref()
    rows=[{m:c for m,c in zip(columns,row)if c}for row in reduced.to_list()]
    rows=[row for row in rows if row]
    return dict(columns=columns,rows=rows,pivots=list(pivots),
                affine=[row for row in rows if all(sum(m)<=1 for m in row)])


def affine_reduce(polynomials,ring,points=None):
    """Remove only coordinates solved by nonzero FIELD constants.

    Return a polynomial reconstruction of all original scalars/points in the
    original ring, with eliminated variables absent. A nonzero constant row
    proves inconsistency; positive-dimensional ideals are otherwise untouched.
    """
    field=ring.domain;active=list(range(ring.ngens));polynomials=list(polynomials)
    reconstruction=list(ring.gens);points=dict(points or {});steps=[]
    while True:
        reduced=rowspace([dict(p)for p in polynomials],field)
        polynomials=[ring.from_dict(row)for row in reduced['rows']]
        constant=next((p for p in polynomials if p and all(sum(m)==0 for m in p)),None)
        if constant is not None:
            return dict(equations=polynomials,active=active,reconstruction=reconstruction,points=points,
                        steps=steps,inconsistent=True)
        linear=next((row for row in reduced['affine']if any(sum(m)==1 for m in row)),None)
        if linear is None:
            return dict(equations=polynomials,active=active,reconstruction=reconstruction,points=points,
                        steps=steps,inconsistent=False)
        mono=next(m for m in linear if sum(m)==1);index=mono.index(1)
        if index not in active:raise ArithmeticError('Eliminated coordinate reappeared')
        coefficient=linear[mono];rest=dict(linear);del rest[mono]
        replacement=-ring.from_dict(rest).mul_ground(field.one/coefficient);variable=ring.gens[index]
        constraint=ring.from_dict(linear)
        polynomials=[p.compose(variable,replacement)for p in polynomials if p!=constraint]
        reconstruction=[p.compose(variable,replacement)for p in reconstruction]
        points={v:tuple(p.compose(variable,replacement)for p in pt)for v,pt in points.items()}
        active.remove(index)
        steps.append(dict(variable=index,coefficient=coefficient,replacement=replacement,
                          constraint=constraint,rowspace_rank=len(reduced['rows'])))
