"""Rim transfer above a basal trapezoid in an all-dimer octagon belt."""
from functools import cache
from itertools import combinations_with_replacement,product
from flint import arb,fmpq
from parquet_c10_quad_pentagon import circles,cos,sin,supports,root
from parquet_c8_quad import WORDS,LABELS
from parquet_f_cap_witnesses import add,sub,scale,dot,cross
from parquet_gj_angle_checks import angle
from parquet_trivalent_ring import trig_ball

@cache
def maxgap(known):
    left=2-sum(map(angle,known))
    sums=[0]+[q for i in range(1,4) for v in combinations_with_replacement(LABELS,i)
              if (q:=sum(map(angle,v)))<left]
    q=max(sums)
    if q>=1:return arb(-1)
    return arb.cos_pi_fmpq(fmpq(q.numerator,q.denominator))

def continue_in_plane(previous,outgoing,current_label,next_label):
    """Outgoing edge after traversing outgoing to the next facet corner."""
    return sub(scale(sub(previous,scale(outgoing,cos(current_label))),sin(next_label)/sin(current_label)),
               scale(outgoing,cos(next_label)))

def possible_horiz(x,y,cap,at_l,horizontal,mode,seed=8):
    h=arb(1)/2;one,zero=arb(1),arb(0)
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(seed)*y,-cos(seed)*y,root(1-y*y)
    e=one,zero,zero
    r=cos(seed),sin(seed),zero
    u=sub(L,H)
    tips=circles(e,u,cos(cap),h)
    if tips is None:return True
    for w in tips:
        if not supports(cross(e,w),(scale(H,-1),u)) or not supports(cross(u,w),(scale(H,-1),e)):continue
        # Q is at the far end of the first cap edge Hw. U is the far end
        # of the free edge at L of the panel F on HL. They coincide for T.
        cap_q=sub(e,scale(w,2*cos(cap)))
        lp=sub(w,scale(u,h+cos(at_l)))
        options=[]
        if mode=='one':
            if dot(lp,r).overlaps(cos(horizontal)):options=[(horizontal,r)]
        else:
            for near in LABELS:
                if sum(map(angle,(4,3,at_l,near,horizontal)))>=2:continue
                inter=circles(lp,r,cos(near),cos(horizontal))
                if inter is None:return True
                old=(scale(u,-1),scale(L,-1),r,lp)
                options.extend((near,z) for z in inter if supports(cross(lp,z),old) and supports(cross(r,z),old))
        for F in WORDS:
            if F[:2]!=(3,at_l):continue
            qlabel=F[-1]
            f_q=sub(u,scale(w,h+cos(qlabel)))
            if dot(cap_q,f_q)<maxgap((cap,qlabel)):continue
            for near,z in options:
                for X in WORDS:
                    if X[0]!=near:continue
                    j=X[1]
                    far=continue_in_plane(z,lp,near,j)
                    if len(F)==3:
                        if not dot(far,cap_q)<maxgap((cap,3,j)):return True
                    else:
                        f_u=continue_in_plane(scale(u,-1),lp,at_l,F[2])
                        if not dot(far,f_u)<maxgap((F[2],j)):return True
    return False

def tztest(x,y,p,q,l,r,seed=8):
    cap=p.right_sector
    if cap!=q.left_sector or cap not in (4,5) or p.left_sector!=3 or q.right_sector!=3:return l,r
    if l is None or r is None:return l,r
    def keep(entries,k):
        kept=[]
        for entry in entries:
            label,hinge,mode=entry
            if not possible_horiz(x,y,cap,k,label,mode,seed):continue
            if k==6 and label==3 and mode=='one' and far_triangle(x,y,cap,seed):
                entry=FarTriangle(entry)
            kept.append(entry)
        return kept
    return keep(l,p.left_neighbor),keep(r,q.right_neighbor)

class FarTriangle(tuple):
    """A horizontal 3 which forces G to have a 3 at its next corner."""

def far_triangle(x,y,cap,seed=8):
    # F has sectors (3,6,6,3) once a 6 at Q is impossible. Then its
    # two rays at U are -w and w-u. A 6 of G at U has its other ray r.
    # The 6,6 link permits at most one further sector, strictly below 120.
    h=arb(1)/2
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(seed)*y,-cos(seed)*y,root(1-y*y)
    e=arb(1),arb(0),arb(0)
    u=sub(L,H)
    rays=circles(e,u,cos(cap),h)
    if rays is None:return False
    for w in rays:
        if not supports(cross(e,w),(scale(H,-1),u)) or not supports(cross(u,w),(scale(H,-1),e)):continue
        cap_q=sub(e,scale(w,2*cos(cap)))
        if not dot(cap_q,u)<maxgap((cap,6)):return False
    projection=h+cos(seed)*h+sin(seed)*sin(3)*x
    gap_cosines=[arb(1),*(cos(i) for i in LABELS if angle(i)<2-2*angle(6))]
    return not projection.contains(0) and all(not projection.overlaps(cosine) for cosine in gap_cosines)
