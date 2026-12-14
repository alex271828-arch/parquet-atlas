"""Angular feasibility for a C5 with only four- and five-valent corners.

At an isolated five-link, its three nonbasal rays may become redundant.
The resulting four-link merges adjacent 60-degree angles into 120 degrees.
The even chain of the other four four-links is increasing; each merged
transfer is decreasing. Thus their order changes at most once per merger.
An open cell can be tested by one strict spherical-link construction.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import pairwise
from flint import arb,ctx

from parquet_c5_quad import ADJACENT,FANS
from parquet_c5_witnesses import canonical
from parquet_c6_quad import trace,domain
from parquet_hp_outer import sin_from_cos
from parquet_layer_links import _interval_convex,cross,dot
from parquet_mixed_chains import trig
from parquet_sixty_44444_belts import reverse,step,compare,interval,end
from parquet_sixty_54444_belts import rat,endpoint_box
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

V=(3,3,3,3)
MERGES=((6,3,3),(3,6,3),(3,3,6))
def rings():
    fs=(V,)+FANS
    paths={(V,)}
    for _ in range(4):
        paths={p+(f,) for p in paths for f in fs if (p[-1][-1],f[0]) in ADJACENT}
    return sorted({canonical(p) for p in paths if (p[-1][-1],3) in ADJACENT})

def chains(r):
    a=r.index(V)
    p=r[a:]+r[:a]+(V,)
    ids=[i for i,v in enumerate(p) if v==V]
    return tuple(tuple((5,f) for f in p[i+1:j]) for i,j in pairwise(ids))

def tip(left,right):
    """Strict convexity of the unique oriented candidate, with interval inputs."""
    cf,sf=trig(5,False)
    c,s=trig(3,False)
    u=(arb(1),arb(0),arb(0));v=(cf,sf,arb(0))
    w=(c,s*left,s*sin_from_cos(left))
    z=(c*cf+s*right*sf,c*sf-s*right*cf,s*sin_from_cos(right))
    known=(w,u,v,z)
    if _interval_convex(known) is False:return False
    g=dot(w,z)
    # The middle point m has dot product 1/2 with both w and z.
    # Its orthogonal projection onto their span is (w+z)/[2(1+g)].
    # Its squared coefficient along w cross z is (1+2g)/[2(1-g)(1+g)^2].
    if 1+2*g<0:return False
    if not -1<g or not g<1:return None
    h2=(1+2*g)/(2*(1-g)*(1+g)**2)
    m=tuple((x+y)/(2*(1+g))+h2.nonnegative_part().sqrt()*t
            for x,y,t in zip(w,z,cross(w,z)))
    return _interval_convex((*known,m))

def interior_witness(path,lo,hi):
    q=(lo+hi)/2; x=rat(q)
    result=tip(interval(trace(path,x)[-1]),interval(x))
    if result is None:raise ArithmeticError(('undecided strict sample',path,q))
    return (q.numerator,q.denominator) if result else None

def single(path):
    d=domain(path)
    if d is None:return dict(status='empty chain')
    def sign(f,x):return compare(step((5,f),trace(path,x)[-1]),x)
    crossings=[f for f in MERGES if sign(f,d[0])>0 and sign(f,d[1])<0]
    # Only open cells matter. Distinct boundaries can be refined until disjoint.
    # Merged boundaries can coincide at a degenerate three-ray link; we also
    # test the full root box with interval arithmetic before ignoring it.
    for bits in (22,37,65,110):
        cuts=[endpoint_box(x,bits) for x in d]
        for f in crossings:
            lo,hi=Fraction(-1),Fraction(1)
            for _ in range(bits):
                q=(lo+hi)/2
                v=sign(f,rat(q))
                if v==0:lo=hi=q;break
                if v>0:lo=q
                else:hi=q
            cuts.append((lo,hi))
        groups=[]
        for a,b in sorted(cuts):
            if groups and a<=groups[-1][1]:
                groups[-1]=(groups[-1][0],max(groups[-1][1],b),True)
            else:groups.append((a,b,False))
        for g,h in pairwise(groups):
            w=interior_witness(path,g[1],h[0])
            if w:return dict(status='strict',witness=w)
        if not any(g[2] and g[0]!=g[1] for g in groups):
            return dict(status='empty split')
        # If distinct crossings potentially share an isolator, reject it only
        # when the oriented five-link is impossible throughout.
        unresolved=False
        for a,b,many in groups:
            if not many or a==b:continue
            l,r=rat(a),rat(b)
            x=interval(l).union(interval(r))
            y=interval(trace(path,l)[-1]).union(interval(trace(path,r)[-1]))
            if tip(y,x) is not False:unresolved=True
        if not unresolved:return dict(status='empty split')
    return dict(status='coincident boundary pending')

def single_worker(r):
    with ctx.workprec(128):
        return dict(ring=r,**single(chains(r)[0]))

def run(workers):
    from multiprocessing import Pool
    rs=rings()
    print('raw',Counter(r.count(V) for r in rs),flush=True)
    with Pool(workers,maxtasksperchild=40) as p:
        rows=list(p.imap_unordered(single_worker,[r for r in rs if r.count(V)==1],chunksize=2))
    rows.sort(key=lambda q:q['ring'])
    save(OUT/'parquet-c5-five-single.json.gz',rows)
    print('single',Counter(q['status'] for q in rows),flush=True)

# The five-link strip is bounded by the three collapsed four-links.
# The formula below includes constant extensions at the ends, as in step().
def strip_checks():
    """Prove the endpoint order used in the five-link envelope.

    With the incoming fold interior, fix its three successive unit rays.
    Their spherical triangle is nondegenerate. Cutting it from the pentagon
    leaves a spherical quadrilateral. At both ends of the diagonal the sum
    of the old triangle angle and the new quadrilateral angle must be < pi.
    The four-link transfer between these two angles is decreasing, hence
    the feasible interval of the outgoing cosine is connected.

    A boundary with an interior incoming angle can only flatten one of the
    other four hinges. Flattening a nonseed ray gives M0,M1,M2. Flattening
    the outgoing seed ray gives cosine -1 and the 168,60,60,60 link.
    A zero-angle degeneration would force all rays onto one geodesic.
    The fixed incoming ray triple excludes that. A flat link with antipodes
    is also impossible, since its two connecting arcs would total >= 360
    degrees, exceeding the 348-degree perimeter.

    The four projected merger domains pair off in the three open strips
    verified below. On each, the two active boundaries cannot coincide.
    Simultaneous adjacent mergers would give an arc of 180 or 228 degrees;
    simultaneous separated mergers leave a fixed spherical triangle at
    an endpoint of its four-link domain. The boundary order and occupancy
    may consequently be decided at one sample per strip. At a common end
    the envelopes are their continuous limits; a strictly convex example
    cannot be isolated because the two prescribed basal folds are interior
    coordinates of the open five-link configuration space.
    """
    M0,M1,M2=[(5,f) for f in MERGES]
    flat=(30,(3,3,3))
    l0,h0=(end(M0,i) for i in (0,1))
    l1,h1=(end(M1,i) for i in (0,1))
    l2,h2=(end(M2,i) for i in (0,1))
    for p,q in ((l1,rat(-1)),(l2,l1),(h2,l0),(end(flat,0),h1),(end(flat,1),h0)):
        assert compare(p,q)==0
    points=(l1,l0,h1,h0)
    for l,h in pairwise(points):
        assert compare(l,h)<0
        q=rat((endpoint_box(l,18)[1]+endpoint_box(h,18)[0])/2)
        lower,upper=(image((5,V),q,z) for z in (False,True))
        assert compare(lower,upper)<0
        y=(interval(lower)+interval(upper))/2
        assert tip(interval(q),y) is True

def ends(c):
    if c[1]==V:return end((5,MERGES[1]),0),end((5,MERGES[0]),1)
    return end(c,0),end(c,1)

@cache
def image(c,x,high):
    if c[1]!=V:return step(c,x)
    if not high:return step((5,MERGES[1]),x)
    f=MERGES[2] if compare(x,end((5,MERGES[0]),0))<=0 else MERGES[0]
    return step((5,f),x)

def maximum(a,b):return a if compare(a,b)>0 else b
def minimum(a,b):return b if compare(a,b)>0 else a

def strip_domains(path):
    ranges=[None]*len(path)
    ranges[-1]=ends(path[-1])
    for i in reversed(range(len(path)-1)):
        rev=reverse(path[i])
        l,h=ends(rev)
        a,b=ranges[i+1]
        lo,hi=maximum(l,a),minimum(h,b)
        if compare(lo,hi)>=0:return
        ranges[i]=image(rev,hi,False),image(rev,lo,True)
    return ranges

def propagate(path,ranges,lo,hi):
    intervals=[]
    for j,c in enumerate(path):
        a,b=ranges[j]
        l,h=maximum(lo,a),minimum(hi,b)
        if compare(l,h)>0:raise ArithmeticError((j,c,l,h))
        lo,hi=image(c,h,False),image(c,l,True)
        intervals.append((lo,hi))
    return intervals

def odd_strip(r,witness=False):
    path=tuple((5,s) for s in r);d=strip_domains(path)
    if d is None:return dict(status='empty chain')
    a,b=d[0]
    lo,hi=propagate(path,d,a,a)[-1]
    if compare(hi,a)<=0:return dict(status='above domain')
    lo,hi=propagate(path,d,b,b)[-1]
    if compare(lo,b)>=0:return dict(status='below domain')
    if not witness:return dict(status='strict')
    # Construct an independent witness at strictly interior dyadic folds.
    # All non-endpoint-generated spokes are checked by the three-dimensional
    # spherical pentagon, independently of the lower/upper strip formula.
    for bits in (15,28,48,72):
        lo,hi=a,b
        for j in range(2*bits):
            aa,bb=endpoint_box(lo,bits)[1],endpoint_box(hi,bits)[0]
            if aa>=bb:break
            x=rat((aa+bb)/2)
            ims=propagate(path,d,x,x)
            l,h=ims[-1]
            if compare(x,l)<=0:lo=x;continue
            if compare(x,h)>=0:hi=x;continue
            z=x;ws=[]
            for k in reversed(range(1,len(path))):
                a1,b1=ims[k-1]
                rev=reverse(path[k])
                if rev[1]!=V:z=step(rev,z);continue
                l,h=maximum(a1,image(rev,z,False)),minimum(b1,image(rev,z,True))
                aa,bb=endpoint_box(l,bits)[1],endpoint_box(h,bits)[0]
                if aa>=bb:break
                v=rat((aa+bb)/2)
                assert tip(interval(v),interval(z)) is True
                ws.append((k,v,z));z=v
            else:
                if path[0][1]!=V:
                    assert compare(z,step(path[0],x))==0
                else:
                    assert tip(interval(x),interval(z)) is True
                    ws.append((0,x,z))
                return dict(status='strict',witness=ws)
            break
    raise ArithmeticError(('witness',r))

def multi_worker(r):
    with ctx.workprec(160):
        j=r.index(V);rr=r[j:]+r[:j]
        return dict(ring=r,offset=j,**odd_strip(rr,witness=r.count(V)>1))

def run_strip(workers):
    from multiprocessing import Pool
    with ctx.workprec(160):strip_checks()
    rs=rings()
    with Pool(workers,maxtasksperchild=40) as p:
        rows=list(p.imap_unordered(multi_worker,rs,chunksize=2))
    rows.sort(key=lambda q:q['ring'])
    save(OUT/'parquet-c5-five-angular.json.gz',rows)
    print(Counter((q['ring'].count(V),q['status']) for q in rows))
if __name__=='__main__':
    import sys
    (run_strip if len(sys.argv)>2 else run)(int(sys.argv[1]))
