"""Isolate the archived fold of D5^3 in its four surviving initial cells."""
from fractions import Fraction
from flint import arb,arb_series,ctx
from parquet_c6_pentagon_stations import OutsideArchive,spokes,read,OUT,tips,menu
from parquet_gj_angle_checks import c,s
from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_mixed_chains import REAL
from parquet_trivalent_ring import trig_ball
from parquet_z_3344_paired_anchors import save


def sine(x):
    return (1-x*x).sqrt()


def transfer(face,fan,x,trig):
    # The convex spherical four-link transfer, evaluated either exactly
    # or as a real ball power series to enclose the first derivative.
    cf,sf=trig(face)
    ca,sa=trig(fan[0]);cb,_=trig(fan[1]);cc,sc=trig(fan[2])
    wx,wy,wz=ca,sa*x,sa*sine(x)
    q=cf*wx+sf*wy
    den=1-q*q
    a,b,k=cc-q*cb,cb-q*cc,(den-cc*cc-cb*cb+2*q*cc*cb).sqrt()
    zx=(a*cf+b*wx-k*sf*wz)/den
    zy=(a*sf+b*wy+k*cf*wz)/den
    return (sf*zx-cf*zy)/sc


def far_gap(u,trig):
    c3,s3=trig(3);c5,s5=trig(5);c6,s6=trig(6)
    h=u*u-1/(2*c3+2)
    y=(s3*s3*h-c6*c5+c3*c3)/(s6*s5)
    x=transfer(6,(5,3,3),y,trig)
    p=(c6*c3+s6*s3*x-c5*c3)/(s5*s3)
    g=c3*c6+s3*s6*h
    # From the known chain (3,6) with gap g, intersect the two 60-degree
    # circles. The external convex intersection has this left fold. Put
    # 1+2g=(2 sin(60)sin(120))u^2 to remove its endpoint square root.
    f=(c6-c3*g)/(2*s3*s3*(1+g))-sine(h)*u*(s3*s6/(1-g)).sqrt()/(1+g)
    gap=c5*c3*c3+s3*(c5*s3*f+s5*c3*p)+s5*s3*(sine(p)*sine(f)-c3*p*f)
    return h,y,x,p,g,f,gap


def run():
    row=read('parquet-c6-quad-angular.json.gz')['rings'][127]
    st=OutsideArchive(row)
    source=read('parquet-c6-pentagon-stations-1048576.json.gz')
    n=source['maximum']
    boxes=[i for i,_ in source['kept'] if i<50000]
    assert boxes==list(range(9779,9783))
    for i in boxes:
        ends=[st.edges(Fraction(j,n)) for j in (i,i+1)]
        z=[a.union(b) for a,b in zip(*ends)]
        h,p=spokes(6,st.r[0],z[-1],z[0])
        assert h+arb(1)/3 < (arb(1)/160)**2
        for kind,w,hs in [('T',(3,3,3),(h,h)),('Z',(3,6),(h,))]:
            opts=menu(w,hs)
            single={a for a,_,_,_,sg in opts if sg}
            # At Z, single implies a trivalent obtuse corner of a Z whose
            # other three corners have degrees at most four. At T, the only
            # possible single label is 3 and pins h=-1/3 in these cells.
            if kind=='T':assert single<={3} and h<0
            rows=tips([opt for opt in opts if not opt[-1]],False)
            rows=[t for t in rows if menu((5,3,t.outerleft),(p,t.fl))!=()]
            if kind=='T':
                assert not any(menu((5,3,t.outerright),(p,t.fr))!=() for t in rows)
            else:
                pairs=[t for t in rows if any(t.right==v.outerright and t.outerright==v.right
                                               and t.fr.overlaps(v.fr) for v in rows)]
                assert {(t.left,t.outerleft,t.right,t.outerright) for t in pairs}=={(3,3,3,3)}
    # A T single has gap 1-2((1-3h)/4)^2=1/2, hence h=-1/3 in our domain.
    # Two missing 3s at an upper Z end require g>=-1/2, hence h>=-1/3.
    q=far_gap(REAL(0),lambda k:(c(k),s(k)))
    h,y,x,p,g,f,gap=q
    assert h==-REAL(1)/3 and g==gap==c(6)
    assert y==boundary_transfer(6,(3,3,5),x)
    assert 9*x**4-6*x**3-7*x*x+6*x-1==0
    assert REAL.lt(st.lo+(st.hi-st.lo)*9781/n,x) and REAL.lt(x,st.lo+(st.hi-st.lo)*9782/n)
    slopes=[]
    for j in range(32):
        u=arb_series([(arb(j)/5120).union(arb(j+1)/5120),1],2)
        d=far_gap(u,trig_ball)[-1][1]
        assert d<0
        slopes.append(str(d))
    # Thus every h>-1/3 gives a (5,3,3) far-flank gap strictly greater
    # than 120 degrees, beyond the complete angular budget at that flank.
    return dict(belt=128,boxes=boxes,denominator=n,pin=float(ball(x)),
                polynomial=[-1,6,-7,-6,9],spoke_cosine='-1/3',negative_derivatives=slopes)


if __name__=='__main__':
    with ctx.workprec(192): r=run()
    save(OUT/'parquet-c6-pentagon-archive-pin.json.gz',r)
    print(r['pin'],len(r['negative_derivatives']))
