"""High-precision spatial Krawczyk finish for nearly tangent surviving boxes."""
from fractions import Fraction as Q
from flint import arb,ctx
import json
import os

def exact(v):
    if isinstance(v,arb):return v
    if isinstance(v,Q):return arb(v.numerator)/v.denominator
    return arb(v)

class Jet:
    def __init__(self,mid,span=None):
        self.mid=mid;self.span=mid if span is None else span
    def __add__(a,b):
        b=constant(b)
        return new(tuple(x+y for x,y in zip(a.mid,b.mid)),tuple(x+y for x,y in zip(a.span,b.span)))
    __radd__=__add__
    def __neg__(a):return Jet(tuple(-x for x in a.mid),tuple(-x for x in a.span))
    def __sub__(a,b):return a+-constant(b)
    def __rsub__(a,b):return constant(b)+-a
    def __mul__(a,b):
        b=constant(b)
        def mul(x,y):
            f,u,v,uu,uv,vv=x; g,s,t,ss,st,tt=y
            return (f*g,u*g+f*s,v*g+f*t,uu*g+2*u*s+f*ss,uv*g+u*t+v*s+f*st,vv*g+2*v*t+f*tt)
        return new(mul(a.mid,b.mid),mul(a.span,b.span))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=constant(b)
        def div(x,y):
            f,u,v,uu,uv,vv=x;g,s,t,ss,st,tt=y
            if not abs(g)>0:raise ValueError('pole')
            h=f/g; hu=(u-h*s)/g; hv=(v-h*t)/g
            return h,hu,hv,(uu-h*ss-2*hu*s)/g,(uv-h*st-hu*t-hv*s)/g,(vv-h*tt-2*hv*t)/g
        return new(div(a.mid,b.mid),div(a.span,b.span))
    def __rtruediv__(a,b):return constant(b)/a
    def sqrt(a):
        def sqrt(x):
            f,u,v,uu,uv,vv=x
            if not f>0:raise ValueError('nonsmooth height')
            h=f.sqrt();hu=u/(2*h);hv=v/(2*h)
            return h,hu,hv,(uu-2*hu*hu)/(2*h),(uv-2*hu*hv)/(2*h),(vv-2*hv*hv)/(2*h)
        return new(sqrt(a.mid),sqrt(a.span))

def constant(v):
    if isinstance(v,Jet):return v
    return Jet((exact(v),arb(0),arb(0),arb(0),arb(0),arb(0)))

def new(mid,b):
    def band(f,u,v):return f+arb(0,(abs(u)*radius[0]+abs(v)*radius[1]).upper())
    v,du,dv,uu,uv,vv=b
    dx=du.intersection(band(mid[1],uu,uv));dy=dv.intersection(band(mid[2],uv,vv))
    return Jet(mid,(v.intersection(band(mid[0],dx,dy)),dx,dy,uu,uv,vv))

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def sc(c,a):return tuple(c*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[j]*b[k]-a[k]*b[j] for j,k in ((1,2),(2,0),(0,1)))

def evaluate(mid,rad,word,sheet):
    global radius
    radius=[exact(x) for x in rad]
    def var(j):
        v=list(constant(mid[j]).mid);v[1+j]=arb(1);v=tuple(v)
        return Jet(v,(v[0]+arb(0,radius[j]),*v[1:]))
    phi=constant((1+arb(5).sqrt())/2);s60=constant(arb(3).sqrt()/2);c108=(1-phi)/2;s108=(1-c108*c108).sqrt()
    N=tuple(constant(q) for q in (0,0,1))
    def tip(a,b,x,sign=1):
        d=(1-x)*(1-x)+x*x;co=((1-x)*(1-x)-x*x)/d;si=2*x*(1-x)/d
        return add(sc(.5,add(a,b)),sc(s60,sub(sc(sign*si,N),sc(co,cross(N,sub(b,a))))))
    def turn(a,b,d,terminal=False):
        if terminal and sheet=='crossed':
            g=sub(b,d);return sub(a,sc((1-2*c108)/dot(g,g),g))
        g=add(b,d);return sub(sc((1+2*c108)/dot(g,g),g),a)
    def lift(a,b,c,k):
        diff=sub(c,b);B=sub(b,a);D=sub(c,a);q=dot(diff,diff)/2;den=2-q
        mid=add(a,sc(1/(2*den),add(B,D)));s=-1 if word>>k&1 else 1
        return add(mid,sc(s*(1.5-q).sqrt()/(den*q.sqrt()),cross(B,diff)))
    p={"start":sc(0,N),"left":(constant(1),constant(0),constant(0)),"middle":(1-c108,s108,constant(0))}
    p["right"]=sc(phi,sub(p["middle"],p["left"]));p["end"]=add(p["left"],sc(phi,sub(p["right"],p["middle"])))
    p["wing_l"]=tip(p["start"],p["left"],var(0));p["wing_r"]=tip(p["right"],p["end"],var(1),int(os.environ["SRP_PAIRED_CHART_SIGN"]))
    p["ray_l"]=add(p["left"],turn(sub(p["start"],p["left"]),sub(p["wing_l"],p["left"]),sub(p["middle"],p["left"])))
    p["ray_r"]=add(p["right"],turn(sub(p["end"],p["right"]),sub(p["middle"],p["right"]),sub(p["wing_r"],p["right"])))
    p["outer_l"]=add(p["ray_l"],sc(phi,sub(p["wing_l"],p["left"])));p["inner_l"]=add(p["wing_l"],sc(phi,sub(p["ray_l"],p["left"])));p["outer_r"]=add(p["wing_r"],sc(phi,sub(p["ray_r"],p["right"])))
    for k,(w,cs) in enumerate([("bridge",("middle","ray_l","ray_r")),("gate_l",("ray_l","inner_l","bridge")),("gate_r",("ray_r","outer_r","bridge"))]):
        p[w]=lift(*(p[i] for i in cs),k)
    diff=sub(p["gate_l"],p["gate_r"]);F=dot(diff,diff)-phi*phi
    p["junction"]=add(p["gate_r"],sc(phi,sub(p["gate_l"],p["bridge"])));p["neighbor"]=add(p["gate_l"],sc(phi,sub(p["gate_r"],p["bridge"])))
    p["tail"]=lift(p["gate_l"],p["inner_l"],p["junction"],3);p["last"]=lift(p["inner_l"],p["outer_l"],p["tail"],4)
    p["tip"]=add(p["junction"],turn(sub(p["gate_l"],p["junction"]),sub(p["tail"],p["junction"]),sub(p["neighbor"],p["junction"]),True))
    p["rim"]=add(p["tip"],sc(phi,sub(p["tail"],p["junction"])));diff=sub(p["last"],p["rim"]);G=dot(diff,diff)-1
    return F,G

def finish_box(cells,sheet):
    ctx.prec=160
    masks={q[3] for q in cells}
    if len(masks)!=1 or next(iter(masks)).bit_count()!=1:return None
    word=next(iter(masks)).bit_length()-1
    bounds=[(min(Q(q[j],2**q[0]) for q in cells),max(Q(q[j]+1,2**q[0]) for q in cells)) for j in (1,2)]
    center=[exact((a+b)/2) for a,b in bounds]
    for _ in range(4):
        F,G=evaluate(center,[0,0],word,sheet)
        a,b=F.mid[1:3];c,d=G.mid[1:3];det=a*d-b*c
        center=[(center[0]-(d*F.mid[0]-b*G.mid[0])/det).mid(),(center[1]-(a*G.mid[0]-c*F.mid[0])/det).mid()]
    # A rounded binary64 center is sufficient; it proposes a box only.
    center=[Q.from_float(float(x)) for x in center]
    for k in (Q(17,16),Q(5,4),Q(3,2),Q(2)):
        rad=[k*max(abs(t-a),abs(t-b)) for t,(a,b) in zip(center,bounds)]
        F,G=evaluate(center,rad,word,sheet)
        a,b=F.mid[1:3];c,d=G.mid[1:3];det=a*d-b*c
        M=[[float(q) for q in (d/det,-b/det)],[float(q) for q in (-c/det,a/det)]]
        J=[F.span[1:3],G.span[1:3]];image=[];lip=arb(0)
        for i,row in enumerate(M):
            B=[int(i==j)-sum(exact(x)*J[k][j] for k,x in enumerate(row)) for j in (0,1)]
            r=sum(abs(y).upper()*exact(v) for y,v in zip(B,rad))
            L=r/exact(rad[i]);lip=max(lip,L.upper())
            offset=-sum(exact(x)*f.mid[0] for x,f in zip(row,[F,G]))+arb(0,r.upper())
            image.append(offset)
        if lip<1 and all(abs(q)<exact(v) for q,v in zip(image,rad)):
            # Round the displayed source interval out; exact fraction bounds define proof.
            import math
            lo=[t-v for t,v in zip(center,rad)];hi=[t+v for t,v in zip(center,rad)]
            return dict(source_cells=len(cells),word=word,terminal_branch=sheet,
                        source='precise.py Hessian-centered spatial Krawczyk',
                        compact_cell=[[math.nextafter(float(l),-math.inf),math.nextafter(float(h),math.inf)] for l,h in zip(lo,hi)],
                        compact_cell_exact=[[str(l),str(h)] for l,h in zip(lo,hi)],
                        norm_upper=str(lip),linear_preconditioner=M,center=[str(x) for x in center],
                        radii=list(map(str,rad)),krawczyk_offsets=list(map(str,image)),precision=ctx.prec)
    return None
