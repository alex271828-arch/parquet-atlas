"""A pentagon and the two successive 60-degree sectors above a basal trapezoid.

Given enclosing input/output base fold cosines in a five-D belt, test the
particular station consisting of a basal Z, an upper pentagon on its top,
and a 3/3 panel along the slant to the raised rectangle tip. This test
applies to a 3-sector on the horizontal rectangle edge at that tip.
"""
from flint import arb

from parquet_f_cap_witnesses import add, cross, dot, scale, sub
from parquet_gj_angle_checks import c, s
from parquet_hp_outer import ball


def supports(normal, rays):
    values = [dot(normal,v) for v in rays]
    return not (any(q>0 for q in values) and any(q<0 for q in values))


def possible(x, y):
    half=arb(1)/2
    s3, C, S, c5=map(ball, (s(3),-c(10),s(10),c(5)))
    sx,sy=(1-x*x).nonnegative_part().sqrt(),(1-y*y).nonnegative_part().sqrt()
    H = half,s3*x,s3*sx
    L = S*y,C*y,sy
    u = sub(L,H)
    e = arb(1),arb(0),arb(0)
    v = -C,S,arb(0)
    # At H the pentagon's outgoing ray w has w.e=c5 and w.u=1/2.
    den=1-u[0]*u[0]
    if not den>0:
        return True
    transverse=(half-c5*u[0])/den
    w0=(c5,transverse*u[1],transverse*u[2])
    rad=1-dot(w0,w0)
    if rad<0:
        return False
    d=scale(cross(e,u),(rad.nonnegative_part()/den).sqrt())
    for w in (add(w0,d),sub(w0,d)):
        if not (supports(cross(u,w),(scale(H,-1),e)) and
                supports(cross(w,e),(scale(H,-1),u))):
            continue
        p=sub(w,u)
        t=sub(e,scale(w,2*c5))
        # A genuine diagonal Z puts the pentagon's next ray t next to
        # the horizontal-base-parallel u. The 5,6 pair permits at most
        # 120 degrees of additional sectors.
        if not dot(t,u)<-half:
            return True
        # If the panel is T, p is the ray from L to its last vertex W.
        # Already 4,3,3 at L. A lone 3 needs gap 60 degrees; a split
        # containing 3 must be 3,3 by its strict 150-degree budget.
        g=dot(p,v)
        if g.contains(half) or g.contains(1):
            return True
        if not 1+g>0 or not 1-g*g>0:
            return True
        z0=scale(add(p,v),half/(1+g))
        rem=1-dot(z0,z0)
        if rem<0:
            continue
        dz=scale(cross(p,v),(rem.nonnegative_part()/(1-g*g)).sqrt())
        for z in (add(z0,dz),sub(z0,dz)):
            old=(scale(u,-1),scale(L,-1),v,p)
            if not (supports(cross(p,z),old) and supports(cross(z,v),old)):
                continue
            # F at L has angle 3, and changes at W to 3 or 6. Its rays
            # at W are z-p or z. In the first case the remaining sum
            # is at most 120 degrees; in the second it is exactly 60.
            last=dot(t,z)
            if not dot(t,sub(z,p)) < -half or last.contains(half) or last.contains(1):
                return True
    return False
