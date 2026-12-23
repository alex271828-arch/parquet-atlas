"""Finite exact seed covers and generic interval reconstruction primitives."""
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import re,sys
BACKEND=Path(__file__).resolve().parents[1]/'backend'
sys.path.insert(0,str(BACKEND))
from trivalent_metric import A,panel,anchored_face,sphere_vertex,Excluded,Unresolved,chord
from algebraic import add,sub,scale,dot,cross,norm

def seeds(faces,plan,max_branches=64):
    p={v:(x,y,A())for v,(x,y)in zip(faces[plan['base']],panel(len(faces[plan['base']])))}
    queue=[(0,p,[])];out=[];opens=[];excluded=0
    while queue:
        stage,p,signs=queue.pop()
        if len(queue)+len(out)>max_branches:
            opens.append('seed branch allowance');break
        if stage==len(plan['seed_steps']):out.append((p,signs));continue
        step=plan['seed_steps'][stage]
        for sign in ((-1,1)if step['kind']=='sphere'else(1,)):
            try:
                if step['kind']=='panel':q=anchored_face(faces[step['face']],step['anchors'],p)
                else:q=sphere_vertex(faces,p,dict(vertex=step['vertex'],anchors=step['anchors']),sign)
                pp=dict(p);pp.update(q)
                if any(all(a==b for a,b in zip(pp[i],pp[j]))for i,j in combinations(pp,2)):raise Excluded('coincident seed labels')
                for f in faces:
                    for i,j in combinations([v for v in f if v in pp],2):
                        if norm(sub(pp[i],pp[j]))!=chord(len(f),f.index(i)-f.index(j)):raise Excluded('seed chord')
                queue.append((stage+1,pp,signs+[sign]))
            except Excluded:excluded+=1
            except Unresolved as e:opens.append(str(e))
    return out,dict(unresolved=opens,excluded_branches=excluded,finite_seed_count=len(out))

@lru_cache(maxsize=2048)
def expression(text):
    """Exact qqbar->SymPy conversion using its polynomial and rational isolation.

    FLINT and SymPy use different root orderings. NEVER transfer a root index.
    The actual qqbar number is selected by exact comparisons with root intervals.
    """
    import sympy as s
    from fractions import Fraction
    m=re.fullmatch(r'PolynomialRootIndexed\(List\(([-0-9, ]+)\), ([0-9]+)\)',text)
    if not m:raise ValueError('Unsupported algebraic serialization')
    coeff=list(map(int,m[1].split(',')));x=s.Symbol('x');p=s.Poly.from_list(coeff[::-1],x)
    # The caller supplies an exact comparator through the source-value cache.
    value=_values[text];index=0
    # Exact radical conversion for quadratic/even polynomials prevents repeated
    # primitive-element searches for the same regular-polygon constants.
    def radicals(cs):
        if len(cs)==2:return [(A(-cs[0])/cs[1],-s.Rational(cs[0],cs[1]))]
        if len(cs)==3:
            c,b,a=cs;disc=b*b-4*a*c
            if disc<0:return []
            return [((A(-b)+sign*A(disc).sqrt())/(2*a),(-b+sign*s.sqrt(disc))/(2*a))for sign in (-1,1)]
        if all(cs[i]==0 for i in range(1,len(cs),2)):
            return [(sign*v.sqrt(),sign*s.sqrt(e))for v,e in radicals(cs[::2])if v.sign()>=0 for sign in(-1,1)]
        return []
    for v,e in radicals(coeff):
        if value==v:return e

    for (lo,hi),mult in s.polys.polytools.intervals(p):
        l=A(Fraction(int(s.numer(lo)),int(s.denom(lo))));h=A(Fraction(int(s.numer(hi)),int(s.denom(hi))))
        if (value-l).sign()>=0 and (h-value).sign()>=0:return s.CRootOf(p,index)
        index+=mult
    raise ValueError('Algebraic value not isolated by its minimal polynomial')
_values={}
def symbolic(a):
    text=a.text();_values[text]=a;return expression(text)

def frame(faces,plan,p):
    h=plan['hinge'];a,b=h['edge'];d=sub(p[b],p[a]);length=norm(d).sqrt()
    if not length:raise Unresolved('coincident circle centers')
    e=scale(d,1/length)
    q=None
    for c in p:
        w=sub(sub(p[c],p[a]),scale(e,dot(sub(p[c],p[a]),e)))
        if norm(w):q=scale(w,1/norm(w).sqrt());break
    if q is None:raise Unresolved('collinear seed frame')
    if h['kind']=='circle':
        v=h['vertex'];r={}
        for f in faces:
            if v in f:
                for k in (a,b):
                    if k in f:r[k]=chord(len(f),f.index(k)-f.index(v))
        offset=(r[a]-r[b]+length*length)/(2*length)
        rad=r[a]-offset*offset
        if rad.sign()<0:raise Excluded('empty two-sphere circle')
        return e,q,cross(e,q),add(p[a],scale(e,offset)),rad.sqrt()
    return e,q,cross(e,q),p[a],A(1)
