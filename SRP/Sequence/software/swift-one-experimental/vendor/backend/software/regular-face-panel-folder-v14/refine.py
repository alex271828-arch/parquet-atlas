"""Tighten original Krawczyk isolators and convert compact coordinates to physical folds."""
from fractions import Fraction
from itertools import combinations
from flint import arb, ctx


def number(q):
    q = Fraction(q)
    return arb(q.numerator)/q.denominator


def endpoint(value, upper, bits):
    """Round an Arb endpoint outwards to an exactly printable dyadic rational."""
    z = (value.upper() if upper else value.lower()).fmpq()
    num, den = int(z.p) << bits, int(z.q)
    m = -((-num)//den) if upper else num//den
    return Fraction(m, 1 << bits)


def intervals(raw):
    box = [(Fraction(lo),Fraction(hi)) for lo,hi in raw]
    if len(box)!=2 or any(lo>hi for lo,hi in box):
        raise ValueError('Invalid two-fold enclosure')
    return box


def tighten(evaluate, box, word, target_bits):
    """At every pass intersect the parent with an outward mean-value Newton image."""
    history=[]
    for _ in range(16):
        if max(hi-lo for lo,hi in box) <= Fraction(1,2**target_bits):
            break
        mid=[(lo+hi)/2 for lo,hi in box]
        radii=[(hi-lo)/2 for lo,hi in box]
        try:
            rows=evaluate(mid,radii,word,'proper')
            a,b=rows[0].mid[1:3];c,d=rows[1].mid[1:3]
            determinant=a*d-b*c
            if not determinant.is_finite() or determinant.contains(0):
                break
            matrix=[[d/determinant,-b/determinant],[-c/determinant,a/determinant]]
            new=[]
            for i,row in enumerate(matrix):
                residual=[int(i==j)-sum(m*f.span[j+1] for m,f in zip(row,rows)) for j in (0,1)]
                radius=sum(abs(v).upper()*number(r) for v,r in zip(residual,radii))
                y=number(mid[i])-sum(m*f.mid[0] for m,f in zip(row,rows))+arb(0,radius.upper())
                if not y.is_finite():
                    return box,history
                lo=max(box[i][0],endpoint(y,False,target_bits+32))
                hi=min(box[i][1],endpoint(y,True,target_bits+32))
                if lo>hi:
                    raise ArithmeticError('Newton refinement lost a certified root')
                new.append((lo,hi))
        except (ValueError,ZeroDivisionError):
            break  # A singular expression cannot be used to narrow this original box.
        if new==box:
            break
        history.append(str(max(h-l for l,h in new)))
        box=new
    return box,history


def refine_root(record, evaluate, target_bits=160):
    """The record comes from this run's existence and uniqueness test, never from a root catalog."""
    with ctx.workprec(target_bits+96):
        box=intervals(record['compact_intervals'])
        if record.get('compact_image') is not None:
            image=intervals(record['compact_image'])
            box=[(max(lo,a),min(hi,b)) for (lo,hi),(a,b) in zip(box,image)]
            if any(lo>hi for lo,hi in box):
                raise ArithmeticError('Disjoint isolator and image')
        box,widths=tighten(evaluate,box,record['word'],target_bits)
        if any(lo<0 or hi>=1 for lo,hi in box):
            raise ValueError('The physical tangent is not finite throughout this enclosure')
        tangents=[(lo/(1-lo),hi/(1-hi)) for lo,hi in box]
        return dict(record,compact_refined=[[str(l),str(h)] for l,h in box],
                    intervals=[[str(l),str(h)] for l,h in tangents],
                    refinement_widths=widths,
                    target_precision_reached=max(h-l for l,h in box)<=Fraction(1,2**target_bits))


def distinct(records):
    """Prove separation in the plane of physical folds, including roots from different sheets."""
    boxes=[intervals(r['intervals']) for r in records]
    return all(any(hi<c or d<lo for (lo,hi),(c,d) in zip(a,b)) for a,b in combinations(boxes,2))
