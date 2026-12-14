"""Transport both flanks of an upper C4 or C5 and match around its far side."""
from itertools import product
from flint import arb
from parquet_c6_quad_rims import LABELS,WORDS,ADJACENT
from parquet_c6_pentagon_stations import menu,WILD
from parquet_c8_quad_tzt import circles,cos,sin,root,supports,continue_in_plane,maxgap
from parquet_f_cap_witnesses import sub,scale,cross,dot
from parquet_gj_angle_checks import angle

def far_menu(x,y,k,at_l,choices):
    if choices is None:return WILD
    h=arb(1)/2;zero=arb(0);one=arb(1)
    e=(one,zero,zero);r=(cos(6),sin(6),zero)
    H=(h,sin(3)*x,sin(3)*root(1-x*x));L=(sin(6)*y,-cos(6)*y,root(1-y*y))
    u=sub(L,H);rays=circles(e,u,cos(k),h)
    if rays is None:return WILD
    out=[]
    def collect(labels,folds):
        opts=menu(tuple(labels),tuple(folds))
        if opts is WILD:return False
        out.extend((a,p) for a,p,_,_,_ in opts)
        return True
    for w in rays:
        if not supports(cross(e,w),(scale(H,-1),u)) or not supports(cross(u,w),(scale(H,-1),e)):continue
        t=sub(e,scale(w,2*cos(k)));p=sub(w,scale(u,h+cos(at_l)))
        for lm,_,mode in choices:
            atL=[]
            if mode=='one':
                if dot(p,r).overlaps(cos(lm)):atL.append((lm,r))
            else:
                for n in LABELS:
                    if sum(map(angle,(4,3,at_l,n,lm)))>=2:continue
                    rr=circles(p,r,cos(n),cos(lm))
                    if rr is None:return WILD
                    old=(scale(u,-1),scale(L,-1),r,p)
                    atL.extend((n,z) for z in rr if supports(cross(p,z),old) and supports(cross(r,z),old))
            for f in WORDS:
                if f[:2]!=(3,at_l):continue
                b=f[-1];v=sub(u,scale(w,h+cos(b)))
                if dot(t,v)<maxgap((k,b)):continue
                d1=(dot(t,v)-cos(k)*cos(b))/(sin(k)*sin(b))
                for n,z in atL:
                    for X in WORDS:
                        if X[0]!=n:continue
                        j=X[1];far=continue_in_plane(z,p,n,j)
                        if len(f)==3:
                            d2=(dot(scale(w,-1),far)-cos(b)*cos(j))/(sin(b)*sin(j))
                            if not collect((k,b,j),(d1,d2)):return WILD
                        else:
                            v_u=continue_in_plane(scale(u,-1),p,at_l,f[2])
                            if dot(v_u,far)<maxgap((f[2],j)):continue
                            if not collect((k,b),(d1,)):return WILD
    return out

def whole_cap(x,y,p,q,l,r):
    k=p.right_sector
    if k not in (4,5) or k!=q.left_sector or p.left_sector!=3 or q.right_sector!=3:return True
    ll=far_menu(x,y,k,p.left_neighbor,l);rr=far_menu(x,y,k,q.right_neighbor,r)
    if ll is WILD or rr is WILD:return True
    if k==4:return any((a,b) in ADJACENT and h.overlaps(j) for a,h in ll for b,j in rr)
    return any(menu((u,k,v),(h,j))!=() for a,h in ll for b,j in rr
               for c,u in ADJACENT if c==a for d,v in ADJACENT if d==b)
