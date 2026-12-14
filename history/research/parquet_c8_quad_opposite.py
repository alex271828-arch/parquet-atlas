"""Transfer fully matched endpoint fans to the far side of their common polygon."""
from functools import cache
from parquet_gj_angle_checks import angle
from parquet_octagon_33_rim import sector_menu,known_chain
from parquet_z_4444_continuous_cover import fan_menu,CLOSED
from parquet_layer_links import dot
from parquet_c8_quad import WORDS,LABELS
from parquet_trivalent_ring import trig_ball

@cache
def next_labels(prev,at):
    return {w[2] for w in WORDS if w[0]==prev and w[1]==at}

def in_budget(word,folds):
    ans=fan_menu(word,folds)
    if ans is None or ans is CLOSED:return ans
    return [r for r in ans if r[0] in LABELS and r[2] in LABELS]

def opposite_end(F,u,v):
    """u,v bound the folds and far corner labels of the two neighbors of F."""
    uk,x=u;vk,y=v
    if len(F)==3:
        return in_budget((uk,F[2],vk),(x,y))!=[]
    a=in_budget((uk,F[-1]),(x,))
    b=in_budget((F[2],vk),(y,))
    if a==[] or b==[]:return False
    if len(F)>4 or a is None or b is None or a is CLOSED or b is CLOSED:return True
    return any(next_labels(al,br) and aa.overlaps(bb) for _,_,al,aa,_ in a for br,bb,_,_,_ in b)

@cache
def neighbor_labels(at):
    return {w[1] for w in WORDS if w[0]==at}

def test_end(rim,hs,p,horiz,reverse):
    """Local transfer from H--L; orient the tip fan's left flank toward L."""
    if horiz is None:return None
    if reverse:
        p=p.__class__(p.right_neighbor,p.right_sector,p.right_fold,p.left_sector,p.left_fold,p.left_neighbor)
    lbl,idx=rim
    w=lbl[::-1] if reverse else lbl
    k=tuple(hs[i] for i in (idx[::-1] if reverse else idx))
    Hmen=sector_menu(w,k)
    if Hmen is None:return horiz
    Lmen=sector_menu((4,3,p.left_neighbor),(hs[0],p.left_fold))
    if Lmen is None:return horiz
    rays=known_chain(w,k)
    dots=dot(rays[0],rays[-1])
    hfar=[]
    for a,ah,b,bh,single in Hmen:
        if (a,b)!=(p.left_sector,p.right_sector) or not ah.overlaps(p.left_fold) or not bh.overlaps(p.right_fold):continue
        if single:
            # The original sector touching the opposite exposed edge is T if
            # a corner triangle, and Z for the short upper edge of a basal Z.
            hfar.append((w[-1],bh))
        else:
            ca,sa=trig_ball(a);cb,sb=trig_ball(b)
            m=(dots-ca*cb)/(sa*sb)
            hfar.extend((z,m) for z in next_labels(p.right_neighbor,b))
    faces=[F for F in WORDS if F[0]==p.left_sector and F[1]==p.left_neighbor]
    out=[]
    for entry in horiz:
        lab,fold,mode=entry
        for a,ax,b,bx,single in Lmen:
            if mode!=('one' if single else 'two') or lab!=a or not fold.overlaps(ax):continue
            # The end across the rectangle top remains unconstrained here.
            lfar=[(z,bx) for z in neighbor_labels(b)]
            if any(opposite_end(F,u,v) for F in faces for u in hfar for v in lfar):
                out.append(entry);break
    return out

def spoke_sides(at_l,at_h,fold,rect,ends):
    """Chain at the far end of H's new edge, contributed by one side."""
    out=[]
    for F in WORDS:
        if (F[0],F[1])!=(at_l,at_h):continue
        if len(F)>3 or ends is None:
            out.append(((F[2],),()))
            continue
        continuation=sector_menu((4,3,at_l),(rect,fold))
        if continuation is None:
            out.append(((F[2],),()))
            continue
        for a,ax,b,bx,single in continuation:
            if any(lab==a and mode==('one' if single else 'two') and d.overlaps(ax)
                   for lab,d,mode in ends):
                out.extend(((z,F[2]),(bx,)) for z in {w[1] for w in WORDS if w[0]==b})
    return out

def ttt_spoke(tip,hinges,p,l,r):
    """Follow the common edge of two sectors completing a TTT apex."""
    word,idx=tip
    folds=tuple(hinges[j] for j in idx)
    top=sector_menu(word,folds)
    if top is None:return True
    chain=known_chain(word,folds)
    g=dot(chain[0],chain[-1])
    for a,ax,b,bx,single in top:
        if (a,b)!=(p.left_sector,p.right_sector) or not ax.overlaps(p.left_fold) or not bx.overlaps(p.right_fold):continue
        if single:return True
        ca,sa=trig_ball(a);cb,sb=trig_ball(b)
        middle=(g-ca*cb)/(sa*sb)
        left=spoke_sides(p.left_neighbor,a,ax,hinges[0],l)
        right=spoke_sides(p.right_neighbor,b,bx,hinges[3],r)
        for lu,lf in left:
            for ru,rf in right:
                if in_budget(lu+ru[::-1],lf+(middle,)+rf[::-1])!=[]:return True
                # The neighbors beyond two true triangles may be one face
                # occupying the remaining sector of the three-face link.
                if lf and rf and lu[0]==ru[0]:
                    c0,s0=trig_ball(lu[0])
                    ca,sa=trig_ball(lu[-1]);cb,sb=trig_ball(ru[-1])
                    gap=ca*cb+sa*sb*middle
                    if (gap.overlaps(c0) and lf[0].overlaps((cb-ca*c0)/(sa*s0))
                            and rf[0].overlaps((ca-cb*c0)/(sb*s0))):return True
    return False

def equilateral_spoke(x,y,*,allow_paired_pentagons=True):
    """Symmetric TTT tip with 3,3 covers at H and at both rectangle ends."""
    from flint import arb
    from parquet_c8_quad_tzt import circles,root,supports,cos,sin
    from parquet_f_cap_witnesses import add,sub,scale,dot,cross
    h=arb(1)/2;one,zero=arb(1),arb(0)
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(8)*y,-cos(8)*y,root(1-y*y)
    u=sub(L,H)
    reflect=lambda v:(-v[0],v[1],v[2])
    ur=reflect(u)
    r=cos(8),sin(8),zero
    # Resolve the symmetric small-circle intersection directly in the yz plane.
    d=1-u[0]*u[0]
    if not d>0:return True
    z0=h*u[1]/d;z1=h*u[2]/d
    k=(d-h*h).nonnegative_part().sqrt()/d
    candidates=[(zero,z0+k*u[2],z1-k*u[1]),(zero,z0-k*u[2],z1+k*u[1])]
    for w in candidates:
        before=(scale(H,-1),reflect(scale(H,-1)))
        if not supports(cross(u,w),before+(ur,)) or not supports(cross(w,ur),before+(u,)):continue
        # F is T or Z. The outgoing direction at L is independent of its shape.
        lp=sub(w,u)
        spokes=circles(lp,r,h,h)
        if spokes is None:return True
        old=(scale(u,-1),scale(L,-1),r,lp)
        ss=[z for z in spokes if supports(cross(lp,z),old) and supports(cross(r,z),old)]
        # Each F supplies 6 at W when it is Z. As a triangle it also brings
        # to W the known adjacent upper sector at L, of label 3 or 6 at W.
        sides=[((6,),u,None)]
        for z in ss:
            for j in (3,6):
                out=sub(z,scale(lp,h+cos(j)))
                sides.append(((3,j),out,j))
        if not ss:continue
        for a,lv,j in sides:
            for b,rv,t in sides:
                end=reflect(rv)
                # Beyond two triangles the two next sectors can be the same facet.
                if j and j==t and dot(lv,sub(ur,w)).contains(1) and dot(end,sub(u,w)).contains(1):return True
                budget=2-sum(map(angle,a+b))
                if budget<=0:continue
                g=dot(lv,end)
                if g.contains(1):return True
                for n in LABELS:
                    if angle(n)>=budget or not g.overlaps(cos(n)):continue
                    if allow_paired_pentagons or n!=5 or a!=b or a!=(3,3):return True
                    # F is triangular and its neighbor G on LW has 3 at
                    # both ends. A pentagon C occurs between the two G faces
                    # at W. Carry its direction along the edge pointing to P.
                    cap=sub(end,scale(lv,2*cos(5)))
                    if not dot(cap,scale(lp,-1))<-h:return True  # G=Z at P
                    gz=dot(cap,r)
                    if gz.contains(1) or gz.overlaps(h):return True  # horizontal Z at P
                    # G=T and the horizontal facet K is triangular. At its
                    # apex P the opposite flank contributes a second G and a
                    # pentagon. Distinct pentagons exceed the angle budget.
                    # Coincident pentagons leave exactly a single 60° wedge.
                    z=add(lv,lp)
                    if dot(cap,sub(r,z)).overlaps(h):return True
    return False
