"""Test the far ends of split 3/3 choices on the same rectangle top."""
from flint import arb
from parquet_layer_links import dot
from parquet_octagon_33_rim import known_chain


def split_pair_possible(x,y):
    """Can two 3+3 selections flank the same horizontal rectangle?

    Only applies to angular types TTT 33/33 and TZT 34/43 with rectangular
    top. Their first ray w lies in the yz plane and w.u=1/2. All the current
    corner-only panels are genuine triangles. An undecidable branch survives.
    """
    from parquet_c8_quad_tzt import circles,cos,sin,maxgap,root,supports
    from parquet_f_cap_witnesses import add,sub,scale,cross
    h=arb(1)/2
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(8)*y,-cos(8)*y,root(1-y*y)
    e=arb(1),arb(0),arb(0)
    r=cos(8),sin(8),arb(0)
    u=sub(L,H)
    rays=circles(e,u,arb(0),h)
    if rays is None:return True
    reflect=lambda v:(-v[0],v[1],v[2])
    folds=[]
    for w in rays:
        t1=scale(H,-1);ur=reflect(u)
        ttt=supports(cross(u,w),(t1,reflect(t1),ur)) and supports(cross(w,ur),(t1,reflect(t1),u))
        tzt=supports(cross(u,w),(t1,e)) and supports(cross(w,e),(t1,u))
        if not ttt and not tzt:continue
        lp=sub(w,u)
        t=(dot(lp,r)-h*h)/(1-h*h)
        if t< -1 or t>1:continue
        # For a boundary face having a 3 at L, its next label is 3 or 6.
        for a,b in ((3,6),(6,3),(6,6)):
            gap=cos(a)*cos(b)+sin(a)*sin(b)*t
            if not gap<maxgap((a,b)):return True
        folds.append(t)
    for t in folds:
        for v in folds:
            chain=known_chain((3,3,3),(t,v))
            if not dot(chain[0],chain[-1])<maxgap((3,3,3)):return True
    return False


def certificate():
    from fractions import Fraction
    from parquet_c8_quad_dimer import ends
    from parquet_z_3344_paired_anchors import save
    from parquet_z_trivalent_totals import OUT
    n=524288
    rejected=[]
    for i in range(26916,26922):
        a,b=Fraction(i,n),Fraction(i+1,n)
        x,y=[l.union(r) for l,r in zip(ends(a),ends(b))]
        assert not split_pair_possible(x,y)
        rejected.append((i,n))
    save(OUT/'parquet-c8-dimer-double-split.json',dict(rejected=rejected))
    return rejected


if __name__=='__main__':
    from flint import ctx
    with ctx.workprec(192):
        print(certificate())
