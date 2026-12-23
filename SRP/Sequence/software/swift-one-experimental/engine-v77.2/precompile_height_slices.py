"""Necessary independent height intervals before further parameter splitting.

Each exact height lies in the union of the recorded closed intervals. Within
one child the new nonnegative height is represented by one shared independent
uncertainty. This relaxes its relation to the previous parameters, never assumes
that relation away for exclusion: every actual configuration is still covered.
The caller retains both signs and all returned intervals, including zero.
"""
from fractions import Fraction
from flint import arb

SCHEMA = 'independent-shared-small-height-slices-v1'


def checked_options(options):
    if options is None:
        return None
    epsilon=Fraction(options['epsilon']);parts=options['parts'];maximum=options.get('max_lifts',1)
    if epsilon<=0 or type(parts)is not int or not 1<=parts<=32 or type(maximum)is not int or maximum!=1:
        raise ValueError('Positive height threshold, bounded parts and exactly one height partition per branch required')
    return dict(epsilon=str(epsilon),parts=parts,max_lifts=maximum,require_zero=bool(options.get('require_zero',True)))


def slices(height2,options,*,root_value,range_of,bounds,ball):
    if options is None:
        return None
    domain=range_of(height2)
    if not domain.is_finite() or domain<0:
        return None
    lo,hi=map(Fraction,bounds(domain));epsilon=Fraction(options['epsilon'])
    if hi>epsilon*epsilon or (options['require_zero'] and lo>0):
        return None
    lo=max(lo,Fraction(0));hi=max(hi,Fraction(0))
    root=range_of(root_value)
    lower,upper=map(Fraction,bounds(root));lower=max(Fraction(0),lower)
    parts=options['parts'];segments=[];values=[]
    for index in range(parts):
        a=lower+(upper-lower)*index/parts;b=lower+(upper-lower)*(index+1)/parts
        sub=ball([str(a),str(b)]).intersection(root)
        # Outward interval balls may overlap adjacent slices; they never leave
        # a gap. Intersection with the prior root bound prevents widening.
        value=height2.space.shared_root(sub,('independent_small_height_slice',))
        values.append(value);segments.append([str(a),str(b)])
    return values,dict(schema=SCHEMA,epsilon=options['epsilon'],parts=parts,
        squared_height_bound=bounds(domain),original_height_bound=bounds(root),
        height_intervals=segments,independent_outer_relaxation=True,
        both_signs_required=True,zero_retained=lower==0)
