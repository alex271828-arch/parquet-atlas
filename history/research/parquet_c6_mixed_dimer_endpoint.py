"""Strict, one-sided vertex and shared-edge tests at the exceptional D4,D5 end."""
from fractions import Fraction
from itertools import product
from flint import arb,ctx
from parquet_c6_quad_rims import Station,WORDS,ADJACENT,LABELS,read,rim_types
from parquet_gj_angle_checks import c,s
from parquet_layer_links import dot,cross,angle
from parquet_mixed_chains import REAL
from parquet_hp_outer import ball
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

class Jet:
    """An algebraic value at the right endpoint, an interval value and slope."""
    def __init__(self,end,value=None,slope=None):
        self.end=end
        self.value=ball(end) if value is None else value
        self.slope=arb(0) if slope is None else slope
    def __add__(self,b):
        return Jet(self.end+b.end,self.value+b.value,self.slope+b.slope)
    def __neg__(self):
        return Jet(-self.end,-self.value,-self.slope)
    def __sub__(self,b):
        return self+-b
    def __mul__(self,b):
        return Jet(self.end*b.end,self.value*b.value,self.slope*b.value+self.value*b.slope)
    def __truediv__(self,b):
        assert not b.value.contains(0)
        return Jet(self.end/b.end,self.value/b.value,(self.slope*b.value-self.value*b.slope)/(b.value*b.value))
    def sqrt(self):
        assert self.value>0,(self.value,self.end,self.slope)
        y=self.value.sqrt()
        return Jet(self.end.sqrt(),y,self.slope/(2*y))
    def sign(self):
        if self.value>0:return 1
        if self.value<0:return -1
        # The right endpoint is omitted. Strict derivative gives a strict
        # sign even when the limiting value is exactly zero.
        if REAL.le(self.end,0) and self.slope>0:return -1
        if REAL.ge(self.end,0) and self.slope<0:return 1
        return 0

def trig(n):
    return Jet(c(n)),Jet(s(n))
ONE=Jet(REAL(1))
ZERO=Jet(REAL(0))
def sine(x):return (ONE-x*x).sqrt()
def chain(labels,folds):
    co,si=trig(labels[0])
    rays=[(ONE,ZERO,ZERO),(co,si,ZERO)]
    for label,h in zip(labels[1:],folds):
        q,u=rays[-2:]
        v=tuple((p-co*r)/si for p,r in zip(q,u))
        t=cross(q,u);sh=sine(h)/si
        co,si=trig(label)
        rays.append(tuple(co*p+si*(h*b+sh*d) for p,b,d in zip(u,v,t)))
    return rays

def possible_convex(rays):
    for j,v in enumerate(rays):
        normal=cross(v,rays[(j+1)%len(rays)])
        for k in range(2,len(rays)):
            if dot(normal,rays[(j+k)%len(rays)]).sign()<0:return False
    return True

def next_options(labels,folds):
    """Possible sector label and fold on the left edge of this partial fan."""
    budget=2-sum(map(angle,labels))
    assert 0<budget<=1
    rr=chain(labels,folds)
    u,v=rr[0],rr[-1];g=dot(u,v)
    if (g-ONE).sign()==0:
        raise ArithmeticError("An already closed fan needs a separate test")
    ca,sa=trig(labels[0])
    for n in LABELS:
        c1,s1=trig(n)
        if angle(n)<budget and (g-c1).sign()==0:
            yield n,(dot(rr[1],v)-ca*c1)/(sa*s1)
    for a,b in product(LABELS,repeat=2):
        if angle(a)+angle(b)>=budget:continue
        p,ps=trig(a);q,qs=trig(b);den=ONE-g*g
        k=(p-g*q)/den;h=(q-g*p)/den
        mid=tuple(k*z+h*y for z,y in zip(u,v));hh=(ONE-dot(mid,mid))/den
        if hh.sign()<0:continue
        h=hh.sqrt()
        w=tuple(z+h*y for z,y in zip(mid,cross(u,v)))
        if possible_convex(rr+[w]):
            yield a,(dot(rr[1],w)-ca*p)/(sa*ps)

def left_possible(l,h,word,newfold):
    # Enough for the joint test: all possible sums are strictly below pi,
    # and usually the budget permits just one missing sector.
    w=l+(word,);f=h+(newfold,);budget=2-sum(map(angle,w))
    if budget<=0:return False
    rr=chain(w,f);g=dot(rr[0],rr[-1])
    if (g-ONE).sign()==0:return True
    if any(angle(i)<budget and (g-trig(i)[0]).sign()==0 for i in LABELS):return True
    for a,b in product(LABELS,repeat=2):
        ab=angle(a)+angle(b)
        if ab<budget and (g-(trig(a)[0]*trig(b)[0]-trig(a)[1]*trig(b)[1])).sign()>=0:
            return True
    return False

def hinges(x):
    # Compute only outgoing D4 basal fold; the angle at a D5 side that is
    # needed below is affine in x and does not require that transfer.
    cf,sf=trig(6);ca,sa=trig(3);cc,sc=trig(4)
    t=ca*cf+sa*x*sf;u=(ca-t*cf)/sf;h=sa*sine(x);p=(ca-t*cc)/sc
    d=u*u+h*h;y=(u*p-h*(d-p*p).sqrt())/d
    left=(cf*cc+sf*sc*y-ca*ca)/(sa*sa)
    right=(cf*ca+sf*sa*x-cc*ca)/(sc*sa)
    cp,sp=trig(5)
    pent=(cf*ca+sf*sa*x-cp*ca)/(sp*sa)
    return left,right,pent

def certify():
    row=read('parquet-c6-quad-angular.json.gz')['rings'][102];st=Station(row)
    partition=read('parquet-c6-quad-grown-65536-4-6-103-107.json.gz')
    cov=next(r for r in partition if r['number']==103)
    n=cov['maximum'];i=min(cov['undecided']);assert cov['undecided']==list(range(i,n))
    x=Jet(st.hi,ball(st.lo+(st.hi-st.lo)*i/n).union(ball(st.hi)),arb(1))
    h,j,p=hinges(x)
    # Actual stations have h at the two sides of the D4--D4 middle
    # edge, j on the neighboring squares and p on the pentagon.
    local={}
    for w,folds,budgetmax in [((5,6),(p,),6),((6,6),(h,),None),((3,3,6),(h,h),None)]:
        rr=chain(w,folds);g=dot(rr[0],rr[-1]);budget=2-sum(map(angle,w))
        if budgetmax:
            assert (g-trig(budgetmax)[0]).sign()<0
            assert max([angle(a) for a in LABELS if angle(a)<budget]+[angle(a)+angle(b) for a,b in product(LABELS,repeat=2) if angle(a)+angle(b)<budget])==angle(budgetmax)
        else:
            assert angle(3)*2>=budget and (g-ONE).sign()!=0
            assert all((g-trig(a)[0]).sign() for a in LABELS if angle(a)<budget)
        local[tuple(sorted(w))]=True
    shared={}
    for w,folds in [((3,3,3),(h,h)),((3,6),(h,))]:
        options=list(next_options(w,folds))
        for a,t in options:
            for b,v in ADJACENT:
                if v==a:assert not left_possible((4,3),(j,),b,t),(w,a,b)
        shared[w]=[a for a,t in options]
    assignments=set().union(*(set(st.choices(b,n,True)) for b in cov['undecided']))
    assert len(assignments)==46
    def blocked(rim):
        for w,ids in rim:
            if tuple(sorted(w))==(5,6) and ids in ((9,),(10,)):return 'pentagon-gap'
            if tuple(sorted(w))==(6,6) and ids in ((3,),(4,)):return 'double-hexagon-gap'
            if w in ((3,3,6),(6,3,3)) and ids==(3,4):return 'triangle-apex-gap'
        for idx,(w,ids) in enumerate(rim):
            if (w,ids)==((4,3),(2,)) and rim[(idx+1)%len(rim)] in [((3,3,3),(3,4)),((3,6),(3,))]:return 'shared-edge'
        raise AssertionError(rim)
    from collections import Counter
    counts=Counter(blocked(rim_types(*words)) for words in assignments)
    return dict(belt=103,closed=0,endpoint_cells=cov['undecided'],denominator=n,
                assignments=len(assignments),exclusions=counts,
                left_sector_labels={''.join(map(str,k)):v for k,v in shared.items()})
if __name__=='__main__':
    with ctx.workprec(192):
        out=certify()
    save(OUT/'parquet-c6-mixed-dimer-endpoint.json',out)
    print(out)
