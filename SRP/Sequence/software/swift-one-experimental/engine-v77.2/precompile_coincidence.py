"""Checked removal of a coincident-anchor normal factor.

Two sphere roots about one moving circle point and fixed anchors may coincide
at an exactly constructed parameter. On a smooth branch N(t0)=0 implies
N(t)/(t-t0) lies in the interval enclosure of N' on the joining interval.
The zero itself is improper (two distinct labels coincide). Both signs of the
next symmetric sphere remain. Unsupported or uncertain conditions do nothing.
"""
from itertools import combinations
from time import monotonic
from fractions import Fraction
from flint import arb,fmpq


def due(deadline):
    if monotonic()>=deadline:raise TimeoutError('coincidence normal allowance')
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]for i in range(3))


def exact_roots(points,radii,A):
    a,b,c=points;u=sub(b,a);v=sub(c,a);uu=dot(u,u);uv=dot(u,v);vv=dot(v,v)
    gram=uu*vv-uv*uv
    if gram.sign()!=1:return []
    h=(radii[0]+uu-radii[1])/2;k=(radii[0]+vv-radii[2])/2
    foot=add(a,scale(add(scale(u,vv*h-uv*k),scale(v,uu*k-uv*h)),1/gram))
    height=radii[0]-dot(sub(foot,a),sub(foot,a))
    if height.sign()!=1:return [] # smooth roots only; no exclusion asserted
    off=scale(cross(u,v),(height/gram).sqrt())
    return [sub(foot,off),add(foot,off)]


def prepare(faces,plan,seed,steps,frame,M,radius,enc,bounds,deadline):
    if plan['hinge']['kind']!='circle':return []
    moving=plan['hinge']['vertex'];fixed=dict(seed);first={};records=[]
    for step in steps:
        due(deadline)
        if step['kind']=='panel' and set(step['anchors'])<=fixed.keys():
            values=M.anchored_face(faces[step['face']],step['anchors'],fixed)
            if any(v in fixed and any(x!=y for x,y in zip(fixed[v],q))for v,q in values.items()):return []
            fixed.update(values)
        elif step['kind']=='sphere' and moving in step['anchors'] and set(step['anchors'])-{moving}<=fixed.keys():
            first[step['vertex']]=list(step['anchors'])
        if step['kind']!='sphere':continue
        for pivot in step['sphere_pivots']:
            if not pivot['symmetric'] or pivot['ordered'][0]!=moving:continue
            pair=pivot['ordered'][1:]
            if not all(v in first for v in pair):continue
            fixed_radii={};valid=True
            for v in pair:
                for a in first[v]:
                    if a==moving:continue
                    r=radius(v,a)
                    if a in fixed_radii and fixed_radii[a]!=r:valid=False
                    fixed_radii[a]=r
            if not valid or radius(pair[0],moving)!=radius(pair[1],moving):continue
            anchors=sorted(fixed_radii);qroots=[]
            for ids in combinations(anchors,3):
                due(deadline)
                qroots=exact_roots([fixed[a]for a in ids],[fixed_radii[a]for a in ids],M.A)
                if qroots:break
            for q in qroots:
                due(deadline)
                if any(dot(sub(q,fixed[a]),sub(q,fixed[a]))!=r for a,r in fixed_radii.items()):continue
                a,b=plan['hinge']['edge']
                proots=exact_roots([fixed[a],fixed[b],q],[radius(moving,a),radius(moving,b),radius(pair[0],moving)],M.A)
                for p0 in proots:
                    due(deadline);pointmap=fixed|{moving:p0};signs=[];definitions=[]
                    for v in pair:
                        ids=first[v];rs=[radius(v,a)for a in ids]
                        roots=exact_roots([pointmap[a]for a in ids],rs,M.A)
                        match=[j for j,x in enumerate(roots)if all(a==b for a,b in zip(x,q))]
                        if len(match)!=1:break
                        signs.append(match[0]);definitions.append(dict(vertex=v,anchors=ids,radii=[bounds(r)for r in rs]))
                    if len(signs)!=2:continue
                    e,qframe,n,origin,rad=frame
                    if rad.sign()!=1:continue
                    w=sub(p0,origin);co=dot(w,qframe)/rad;si=dot(w,n)/rad
                    if co*co+si*si!=M.A(1) or any(x!=y for x,y in zip(w,scale(add(scale(qframe,co),scale(n,si)),rad))):continue
                    charts={}
                    for chart,den in [('direct',1+co),('reciprocal',1-co)]:
                        if not den:continue
                        t0=si/den
                        if (t0+1).sign()<0 or (1-t0).sign()<0:continue
                        charts[chart]=dict(exact=t0.text(),bounds=bounds(t0))
                    if not charts:continue
                    records.append(dict(target=step['vertex'],moving=moving,pair=pair,charts=charts,
                        fixed=[[v,enc(fixed[v])]for v in sorted(set(a for d in definitions for a in d['anchors'])-{moving})],
                        definitions=definitions,signs=signs,coincidence=[x.text()for x in q],parameter_point=[x.text()for x in p0],
                        both_target_signs_required=True))
    return records


class Jet:
    """Outward value and first derivative on one real parameter interval."""
    def __init__(self,value,derivative=0):self.v=arb(value);self.d=arb(derivative)
    @staticmethod
    def lift(x):return x if isinstance(x,Jet)else Jet(x)
    def __add__(self,x):x=self.lift(x);return Jet(self.v+x.v,self.d+x.d)
    __radd__=__add__
    def __neg__(self):return Jet(-self.v,-self.d)
    def __sub__(self,x):return self+-self.lift(x)
    def __rsub__(self,x):return self.lift(x)+-self
    def __mul__(self,x):x=self.lift(x);return Jet(self.v*x.v,self.d*x.v+self.v*x.d)
    __rmul__=__mul__
    def inverse(self):
        if self.v.contains(0):raise ArithmeticError('uncertain derivative denominator')
        return Jet(1/self.v,-self.d/(self.v*self.v))
    def __truediv__(self,x):return self*self.lift(x).inverse()
    def __rtruediv__(self,x):return self.lift(x)*self.inverse()
    def sqrt(self):
        if not self.v>0:raise ArithmeticError('sphere root not proved smooth')
        r=self.v.sqrt();return Jet(r,self.d/(2*r))


def ball(pair):
    a,b=map(Fraction,pair)
    return arb(fmpq(a.numerator,a.denominator)).union(arb(fmpq(b.numerator,b.denominator)))


def jet_roots(points,radii):
    a,b,c=points;u=sub(b,a);v=sub(c,a);uu=dot(u,u);uv=dot(u,v);vv=dot(v,v)
    gram=uu*vv-uv*uv
    if not gram.v>0:raise ArithmeticError('sphere centers not proved independent')
    h=(radii[0]+uu-radii[1])/2;k=(radii[0]+vv-radii[2])/2
    foot=add(a,scale(add(scale(u,vv*h-uv*k),scale(v,uu*k-uv*h)),1/gram))
    height=radii[0]-dot(sub(foot,a),sub(foot,a))
    off=scale(cross(u,v),(height/gram).sqrt())
    return [sub(foot,off),add(foot,off)]


def normal(records,target,ordered,current,frame,chart,endpoints,deadline):
    for record in records:
        if record['target']!=target or record['moving']!=ordered[0] or set(record['pair'])!=set(ordered[1:])or chart not in record['charts']:continue
        due(deadline);t0=ball(record['charts'][chart]['bounds']);domain=ball(endpoints);joining=domain.union(t0)
        if joining.rad()>arb(1)/65536:continue # cost gate only
        try:
            t=Jet(joining,1);tt=t*t;den=1+tt;co=(1-tt)/den if chart=='direct'else(tt-1)/den;si=2*t/den
            vector=lambda rows:tuple(Jet(ball(row))for row in rows)
            p=add(vector(frame['origin']),scale(add(scale(vector(frame['q']),co),scale(vector(frame['n']),si)),Jet(ball(frame['radius']))))
            known={v:vector(q)for v,q in record['fixed']};known[record['moving']]=p;chosen=[]
            for definition,expected in zip(record['definitions'],record['signs']):
                roots=jet_roots([known[a]for a in definition['anchors']],[Jet(ball(r))for r in definition['radii']])
                v=definition['vertex'];matches=[i for i,q in enumerate(roots)if all((x.v-y).contains(0)for x,y in zip(q,current[v]))]
                if matches!=[expected]:break
                chosen.append(roots[expected])
            if len(chosen)!=2:continue
            numerator=cross(sub(chosen[0],p),sub(chosen[1],p));direction=tuple(x.d for x in numerator)
            norm=sum((x*x for x in direction),arb(0))
            if not norm>0:continue
            result=scale(direction,1/norm.sqrt())
            if any(not x.is_finite()for x in result):continue
            return result,dict(rule='exact coincidence and interval derivative',pair=record['pair'],critical=record['charts'][chart]['exact'],signs=record['signs'])
        except ArithmeticError:continue
    return None,None
