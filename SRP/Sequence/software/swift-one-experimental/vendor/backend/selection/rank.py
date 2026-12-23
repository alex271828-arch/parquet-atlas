"""Certify local rank two for pairs of unused geometric constraints on regular fold sheets.

This is a planner, never an exclusion predicate. A rank witness concerns an open
germ of a construction sheet; it is not required to satisfy the unused constraints.
Failure to obtain a witness does not establish dependence.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from random import Random
from time import monotonic

from flint import arb, ctx


class Irregular(Exception):
    """This sample does not separate a pivot, denominator or signed height."""


@dataclass(frozen=True, slots=True)
class Jet:
    value: arb
    dx: arb
    dy: arb

    @staticmethod
    def of(x):
        return x if isinstance(x,Jet) else Jet(arb(x),arb(0),arb(0))

    def __add__(self,other):
        b=Jet.of(other)
        return Jet(self.value+b.value,self.dx+b.dx,self.dy+b.dy)
    __radd__=__add__

    def __neg__(self):
        return Jet(-self.value,-self.dx,-self.dy)

    def __sub__(self,other):
        return self+-Jet.of(other)

    def __rsub__(self,other):
        return Jet.of(other)+-self

    def __mul__(self,other):
        b=Jet.of(other)
        return Jet(self.value*b.value,self.dx*b.value+self.value*b.dx,
                   self.dy*b.value+self.value*b.dy)
    __rmul__=__mul__

    def __truediv__(self,other):
        b=Jet.of(other)
        if b.value.contains(0):raise Irregular
        v=self.value/b.value
        return Jet(v,(self.dx-v*b.dx)/b.value,(self.dy-v*b.dy)/b.value)

    def __rtruediv__(self,other):
        return Jet.of(other)/self

    def sqrt(self):
        if not self.value>0:raise Irregular
        v=self.value.sqrt()
        return Jet(v,self.dx/(2*v),self.dy/(2*v))


def variables(x,y):
    """Independent exact dyadic/rational fold coordinates, enclosed by Arb."""
    def real(v):return arb(str(v)) if isinstance(v,Fraction) else arb(v)
    return Jet(real(x),arb(1),arb(0)),Jet(real(y),arb(0),arb(1))


def circle(t,side):
    """One of the two closed half-angle charts covering a full circle."""
    if side not in (-1,1):raise ValueError('Cosine chart sign must be +1 or -1')
    s=t*t;den=1+s
    return side*(1-s)/den,2*t/den


def classify_pairs(jets,pairs=None):
    """Return only certified rank-two observations from a mapping label -> Jet.

    The angle separation is the absolute sine of the angle of the two gradients
    in these particular half-angle coordinates. Its lower bound is a ranking
    diagnostic; its magnitude is not invariant under reparametrization.
    """
    selected=combinations(jets,2) if pairs is None else pairs
    out=[]
    for a,b in selected:
        u,v=jets[a],jets[b]
        det=u.dx*v.dy-u.dy*v.dx
        if not det.is_finite() or det.contains(0):continue
        n0=(u.dx*u.dx+u.dy*u.dy).sqrt()
        n1=(v.dx*v.dx+v.dy*v.dy).sqrt()
        quality=abs(det)/(n0*n1) if n0>0 and n1>0 else arb(0)
        safe=int((quality.lower()*1000000).lower().floor().unique_fmpz())
        out.append(dict(pair=[a,b],determinant=str(det),angle_sine_lower=str(quality.lower()),
                        angle_sine_lower_millionths=max(0,safe),
                        gradients=[[str(u.dx),str(u.dy)],[str(v.dx),str(v.dy)]],
                        values=[str(u.value),str(v.value)]))
    return out


def _scalar(x):
    return x.value if isinstance(x,Jet) else x


def _constant(n,cache):
    if n not in cache:
        angle=arb.pi()/n
        cache[n]=angle.cos()/angle.sin()
    return cache[n]


def _evaluate(circuit,angles,charts,word,derivatives,corners):
    """Evaluate all positional gates; reject rather than differentiate at a singularity."""
    x,y=variables(*angles) if derivatives else (arb(str(angles[0])),arb(str(angles[1])))
    seeds=[circle(t,c) for t,c in zip((x,y),charts)]
    bynode={row['node']:(k,row['radicand']) for k,row in enumerate(circuit['heights'])}
    nodes=circuit['nodes'];values=[]
    for i,(op,*args) in enumerate(nodes):
        if op=='int':v=arb(args[0])
        elif op in ('seedcos','seedsin'):v=seeds[args[0]][op=='seedsin']
        elif i in bynode:
            k,rad=bynode[i]
            if rad>=i:raise ValueError('Circuit signed-height gates must follow their radicands')
            h=values[rad]
            if not _scalar(h)>0:raise Irregular
            v=h.sqrt()
            if not (word>>k)&1:v=-v
        elif op=='var' and args[0].startswith('corner_'):
            n=int(args[0][len('corner_'):])
            if n<3:raise ValueError('Invalid regular face size')
            v=_constant(n,corners)
        elif op in ('+','-','*','/'):
            a,b=[values[j] for j in args]
            if op=='+':v=a+b
            elif op=='-':v=a-b
            elif op=='*':v=a*b
            else:
                if _scalar(b).contains(0):raise Irregular
                v=a/b
        else:raise ValueError('Unsupported fold-circuit gate '+op)
        if derivatives:v=Jet.of(v)
        values.append(v)
    for op,i,j in circuit.get('assertions',[]):
        if op=='>' and not _scalar(values[i])>_scalar(values[j]):raise Irregular
    return values


def _schedule(samples):
    # Prefer quartile points on all four complete charts, then use interior
    # dyadics so each stored sample can be reconstructed exactly.
    random=Random(173)
    starts=[(Fraction(-1,2),Fraction(1,2)),(Fraction(1,2),Fraction(-1,2)),
            (Fraction(1,4),Fraction(1,2)),(Fraction(-1,2),Fraction(-1,4))]
    for k in range(samples):
        charts=((1,1),(1,-1),(-1,1),(-1,-1))[k%4]
        t=starts[k//4] if k<16 else tuple(Fraction(random.randrange(-63,64,2),64) for _ in range(2))
        yield t,charts


def witnesses(circuit,*,samples=64,max_words=128,seconds=1.5,precision=144,
              chart_samples=None,pairs=None):
    """Search bounded samples for an exact determinant witness per unused chord pair.

    Supply user-selected point/semicircle pairs in chart_samples if desired.
    word bit i is +sqrt(radicand_i) when set. Singular samples and untested
    sheets remain open. This routine deliberately supplies no global rank flag.
    """
    if len(circuit['seed_edges'])!=2:raise ValueError('Two distinct physical folds required')
    if min(samples,max_words,precision)<1 or seconds<0:raise ValueError('Invalid sample allowance')
    rows={}
    for r in circuit['closures']:
        if r['kind'] in ('fourth_neighbor','joining_distance'):
            rows.setdefault(tuple(sorted(r['edge'])),(r['lhs'],r['rhs']))
    wanted={tuple(sorted(p)) for p in (pairs if pairs is not None else combinations(rows,2))}
    if any(a not in rows or b not in rows or a==b for a,b in wanted):
        raise ValueError('Each rank pair needs two different unused chords')
    remaining=set(wanted);found=[];tested=regular=points=0;started=monotonic()
    schedule=_schedule(samples) if chart_samples is None else chart_samples
    heights=len(circuit['heights']);total=1<<heights
    if max_words>=total:words=tuple(range(total))
    else:words=tuple(sorted(Random(172).sample(range(total),max_words)))
    with ctx.workprec(precision):
        corners={}
        for point,charts in schedule:
            if not remaining or (seconds and monotonic()-started>=seconds):break
            points+=1;point=tuple(map(Fraction,point));charts=tuple(charts)
            for word in words:
                if not remaining or (seconds and monotonic()-started>=seconds):break
                tested+=1
                try:
                    _evaluate(circuit,point,charts,word,False,corners)
                    vals=_evaluate(circuit,point,charts,word,True,corners)
                except Irregular:continue
                regular+=1
                jets={edge:vals[l]-vals[r] for edge,(l,r) in rows.items()}
                for cert in classify_pairs(jets,sorted(remaining)):
                    a,b=cert['pair'];remaining.remove((a,b))
                    cert.update(sample=[str(t) for t in point],charts=list(charts),word=word,
                                signed_heights=heights)
                    found.append(cert)
    return dict(scope='Rank of signed distance residuals at a regular sample; no claim about roots, every branch, embedding, or exhaustion.',
                folds=circuit['seed_edges'],precision_bits=precision,samples=points,signed_samples=tested,
                regular_samples=regular,pairs=len(wanted),witnesses=found,unwitnessed=sorted(remaining),
                seconds=monotonic()-started)
