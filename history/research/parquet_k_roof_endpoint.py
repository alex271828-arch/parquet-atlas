"""One-sided certificate at the degenerate (3,3,3) eave y=-u.

Parameterize by the cosine x on the *other* eave edge. At x=u all
three roof spokes agree. On the strict interval e<s<d0<d, where e is
the eave spoke, s the mixed roof spoke and d the central roof spoke.
The equality checks below are in the real algebraic closure, and the
derivative checks use outward-rounded Arb Taylor coefficients.
"""
from fractions import Fraction

from flint import arb, arb_series, ctx

from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer, quad_domain
from parquet_k_quad_roof import CAT,T
from parquet_layer_links import cross,dot,interval_outer_link
from parquet_mixed_chains import REAL,trig
from parquet_octagon_33_rim import sector_menu
from parquet_octagon_44_roots import rational
from parquet_trivalent_ring import trig_ball

CUTOFF = Fraction(-154700537,10**9)


def transfer(f,x,exact=False):
    cf,sf = trig(f,True) if exact else trig_ball(f)
    c,s = trig(3,True) if exact else trig_ball(3)
    t = c*cf+s*sf*x
    ell,h = (c-t*cf)/sf, s*(1-x*x).sqrt()
    p=(c-t*c)/s
    norm=ell*ell+h*h
    return (ell*p-h*(norm-p*p).sqrt())/norm


def spoke(f,x,exact=False):
    cf,sf = trig(f,True) if exact else trig_ball(f)
    c,s = trig(3,True) if exact else trig_ball(3)
    return (c*cf+s*sf*x-c*c)/(s*s)


def rays(labels,folds):
    # The unrounded formula also works for Arb Taylor series.
    c,s=trig_ball(labels[0])
    zero=0*folds[0]
    result=[(1+zero,zero,zero),(c+zero,s+zero,zero)]
    for label,d in zip(labels[1:],folds):
        a,b=result[-2:]
        normal=cross(a,b)
        inward=tuple((u-c*v)/s for u,v in zip(a,b))
        h=(1-d*d).sqrt()/s
        c,s=trig_ball(label)
        result.append(tuple(c*v+s*(d*w+h*z) for v,w,z in zip(b,inward,normal)))
    return result


def two_sector_fold(labels,folds,left,right):
    chain=rays(labels,folds)
    u,v=chain[0],chain[-1]
    g=dot(u,v)
    den=1-g*g
    p,ps=trig_ball(left)
    q,_=trig_ball(right)
    a,b=(p-g*q)/den,(q-g*p)/den
    mid=tuple(a*z+b*w for z,w in zip(u,v))
    h=((1-dot(mid,mid))/den).sqrt()
    w=tuple(z+h*n for z,n in zip(mid,cross(u,v)))
    c,s=trig_ball(labels[0])
    return (dot(chain[1],w)-c*p)/(s*ps)


def keys(menu):
    assert menu is not None
    return {(a,b,single) for a,_,b,_,single in menu}


def endpoint_certificate():
    with ctx.workprec(160):
        lo,u=quad_domain(12,T)
        assert lo==-u and u==2/REAL(3).sqrt()-1
        d0=spoke(6,-u,True)
        assert transfer(12,u,True)==-u and transfer(6,-u,True)==-u
        assert d0==spoke(12,u,True)
        assert (3*d0-1)/4==trig(12,True)[0]
        # At equal spoke d0 the symmetric 60,60,60 gap is 120 degrees.
        assert (7+6*d0-9*d0*d0)/8==trig(6,True)[0]

        xmin=u-REAL(1)/10000
        ymax=boundary_transfer(12,T,xmin)
        assert REAL.gt(ymax,REAL(rational(CUTOFF)))
        x=ball(xmin).union(ball(u))
        # The eave-to-roof cosine transfer is strictly decreasing. Thus its
        # exact endpoint images bound the three spokes tightly.
        y=ball(-u).union(ball(ymax))
        d=spoke(6,y)
        s=spoke(6,ball(transfer(6,ymax,True)).union(ball(-u)))
        e=spoke(12,x)
        tx=arb_series([x,1],2)
        assert (spoke(12,tx)-spoke(6,transfer(6,transfer(12,tx))))[1]>0
        # s<d0<d by strict decrease of transfer(6,.); e<s by the last
        # derivative and the equality at x=u.
        assert CAT.neighbors(3)=={3,6,12}
        for a in (6,12):
            assert interval_outer_link((a,6),(e,)) is False
            assert interval_outer_link((a,3,3),(e,s)) is False

        # A mixed Z has two (6,3) tips. At either the single 150-degree
        # sector and the 60+90 pair are strictly shorter than the gap,
        # since the gap cosine (3v-1)/4 is strictly less than cos(150).
        rng=e.union(s)
        opts=set(keys(sector_menu((6,3),(rng,))))
        assert opts <= {(12,12,True),(3,4,False),(4,3,False),(5,3,False),(3,5,False)}
        zvals=[]
        for left,right in ((3,5),(5,3)):
            f=two_sector_fold((6,3),(arb_series([rng,1],2),),left,right)
            assert f[1]<0
            zvals.append(f[0])
        assert not zvals[0].overlaps(zvals[1])
        # Each candidate shared fold is strictly monotone and e != s.

        # A mixed T has three 60-degree sectors. The gap cosine increases
        # strictly with both internal spokes, so there is no 120-degree
        # sector or 60+60 completion when e,s<d0.
        rng=e.union(s).union(d)
        opts=keys(sector_menu((3,3,3),(s,e)))
        assert opts <= {(6,6,True),(3,3,False),(3,4,False),(4,3,False)}
        for j in (0,1):
            t=tuple(arb_series([rng,int(i==j)],2) for i in (0,1))
            assert rays((3,3,3),t)[-1][0][1]>0
            for left,right in ((3,4),(4,3)):
                assert two_sector_fold((3,3,3),t,left,right)[1]<0
        # Both mixed boundary folds are strictly greater than their
        # same-branch central-T counterparts, since s,e<d. Eliminate
        # cross-branch coincidences and the central-Z possibilities.
        mixed=[(a,b,two_sector_fold((3,3,3),(s,e),a,b)) for a,b in ((3,4),(4,3))]
        center_t=sector_menu((3,3,3),(d,d))
        center_z=sector_menu((3,6),(d,))
        assert center_t is not None and center_z is not None
        for a,b,t in mixed:
            assert all(not t.overlaps(v) for n,v,k,_,single in center_t if (a,b,False)!=(n,k,single))
            assert all(not t.overlaps(v) for _,v,_,_,_ in center_z)
    return str(CUTOFF)


if __name__=='__main__':
    print(endpoint_certificate())
