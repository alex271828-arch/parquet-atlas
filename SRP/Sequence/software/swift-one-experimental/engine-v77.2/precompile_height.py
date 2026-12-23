"""Retain small fixed-affine residuals using an exact four-point identity.

For any fixed rational alpha,beta, r=x-(1-alpha-beta)a-alpha*b-beta*c.
Its squared norm is a linear combination of the six squared pair distances.
No Gram division or rank assumption enters that identity. A sphere-foot
estimate only selects useful rational coefficients; both signs and tangencies
obey the same resulting bound. The threshold is a cost trigger, not an axiom.
"""
from fractions import Fraction
from flint import arb

SCHEMA='persistent-small-height-v1'
MAX_SQUARED_NORM=Fraction(1,100)


def _range(value):return value.range if hasattr(value,'range')else value
def _bounds(value):
    value=_range(value)
    if not value.is_finite():return None
    return [str(value.lower().fmpq()),str(value.upper().fmpq())]
def _scalar(value):return arb(value.numerator)/value.denominator
def _rational_center(value):
    value=_range(value)
    if not value.is_finite():return None
    # One deterministic, inexpensive coefficient choice. The subsequent norm
    # identity is valid for every rational choice, including this approximation.
    return Fraction(str(value.mid().fmpq())).limit_denominator(16)


def _existing(existing,key):
    if (existing.get('schema')!=SCHEMA or existing.get('key')!=key
            or existing.get('excluded')is not False):
        raise ValueError('Changed persistent height identity')
    coefficients=existing.get('coefficients',[])
    if len(coefficients)!=4 or [row[0]for row in coefficients]!=key:
        raise ValueError('Changed persistent height support')
    values=[Fraction(row[1])for row in coefficients]
    if values[0]!=1 or sum(values)!=0:
        raise ValueError('Invalid fixed affine residual coefficients')
    alpha,beta=-values[2],-values[3]
    if values[1]!=alpha+beta-1:
        raise ValueError('Changed fixed affine residual coefficients')
    bounds=existing.get('squared_norm',[])
    if len(bounds)!=2:raise ValueError('Missing persistent height bound')
    lo,hi=map(Fraction,bounds)
    if not 0<=lo<=hi<=MAX_SQUARED_NORM:
        raise ValueError('Invalid persistent height bound')
    return alpha,beta,(lo,hi)


def sphere_fact(target,ids,radii,uu,uw,ww,gram,*,symmetric=False,existing=None):
    """Return None, a JSON bound, or an explicit necessary contradiction.

    Inputs enclose A=|x-a|^2,B=|x-b|^2,C=|x-c|^2,U=|b-a|^2,
    V=|c-a|^2,S=(b-a).(c-a). Caller supplies sound original metric/enclosure
    premises. An existing fact freezes its exact coefficients and is narrowed
    by intersection. ``symmetric`` affects coefficient selection only.
    """
    ids=list(ids);key=[target,*ids]
    if len(ids)!=3 or any(type(v)is not int for v in key)or len(set(key))!=4:
        raise ValueError('Four distinct normalized vertex labels required')
    if len(radii)!=3:raise ValueError('Three squared radii required')
    A,B,C=radii;old=None
    if existing is not None:
        alpha,beta,old=_existing(existing,key)
    else:
        h=(A+uu-B)/2;k=(A+ww-C)/2
        if symmetric:
            denominator=uu+uw
            if not _range(denominator)>0:return None
            alpha=beta=_rational_center(h/denominator)
        else:
            if not _range(gram)>0:return None
            alpha=_rational_center((ww*h-uw*k)/gram)
            beta=_rational_center((uu*k-uw*h)/gram)
        if alpha is None or beta is None:return None
    # Group coefficients exactly before interval evaluation. In the five-unit
    # case alpha=beta=1, this is exactly 3-|b-c|^2, without a normal or Gram.
    D=uu+ww-2*uw
    terms=((1-alpha-beta,A),(alpha,B),(beta,C),
           (alpha*(alpha+beta-1),uu),(beta*(alpha+beta-1),ww),
           (-alpha*beta,D))
    q=arb(0)
    for coefficient,value in terms:
        if coefficient:q=q+_scalar(coefficient)*value
    measured=_bounds(q)
    if measured is None:return dict(existing)if existing is not None else None
    lower,upper=map(Fraction,measured)
    # Discarded prospective facts need no serialized premises. An existing
    # persistent fact still intersects its previous bound below.
    if old is None and upper>MAX_SQUARED_NORM:return None
    coefficients=[[label,str(value)]for label,value in zip(key,
                   (Fraction(1),alpha+beta-1,-alpha,-beta))]
    premises=dict(squared_radii=[_bounds(x)for x in radii],
                  center_squared_lengths=[_bounds(uu),_bounds(ww)],
                  center_dot=_bounds(uw),opposite_squared_distance=_bounds(D),
                  identity_squared_norm=measured)
    if old is not None:premises['previous_squared_norm']=list(map(str,old))
    result=dict(schema=SCHEMA,key=key,coefficients=coefficients,premises=premises)
    if upper<0:
        return dict(result,excluded=True,reason='negative fixed affine residual squared norm',
                    squared_norm=measured)
    lower=max(Fraction(0),lower)
    if old is not None:lower=max(lower,old[0]);upper=min(upper,old[1])
    if lower>upper:
        return dict(result,excluded=True,reason='persistent height bounds disjoint',
                    squared_norm=[str(lower),str(upper)])
    if upper>MAX_SQUARED_NORM:return None
    return dict(result,excluded=False,squared_norm=[str(lower),str(upper)],
                radius_threshold='1/10',rule='fixed affine residual metric identity')
