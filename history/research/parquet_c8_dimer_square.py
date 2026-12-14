"""A symmetric C8 dimer closure with four upper trapezoids and a square."""
from flint import ctx
from parquet_c8_quad import D, edge_folds
from parquet_c8_archive import BASE, nonfamily
from parquet_c20_collar import code
from parquet_decagon_333_closures import verified_code
from parquet_f_cap_witnesses import add,sub,dot
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL
from parquet_rim10_family_geometry import angles_for
from parquet_rim10_realization import exact_expression
from parquet_sixty_q27_exact_read import read_exact
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

POLY=(-7,-22,13,48,-24,-8,4)
def pin():
    expr="PolynomialRootNearest(List(-7,-22,13,48,-24,-8,4),Decimal('-0.506099'))"
    y=read_exact(expr)
    r=1/REAL(2).sqrt();h=REAL(1)/2
    q=y+h-r
    x=2*q/REAL(3).sqrt()
    assert edge_folds((D,D[::-1])*4,0,x)==(y,x)*4
    return x,y

def realize(opened=False):
    x,y=pin()
    r=1/REAL(2).sqrt();h=REAL(1)/2;zero=REAL(0)
    q=y+h-r
    H=(h,q,(3*h*h-q*q).sqrt())
    L=(r*y,r*y,(1-y*y).sqrt())
    w=(zero,-y,L[2])
    u=sub(L,H);assert dot(H,L)==h and dot(w,u)==h
    W=add(H,w);lp=sub(W,L)
    assert dot(lp,(-r,r,zero))==-h
    center=(h,h+r,zero)
    refl=lambda v:(-v[0],v[1],v[2])
    left=(zero,zero,zero)
    right=(2*h,zero,zero)
    local=[left,right,L,add(right,refl(L)),H,H,W,W]
    points=[]
    ids=[]
    for i in range(4):
        row=[]
        for j,v in enumerate(local):
            a,b,z=sub(v,center)
            if opened:
                # Minkowski addition of a horizontal square of unit side.
                a+=h if j%2 else -h
                b-=h
            for _ in range(i):a,b=-b,a
            point=(a,b,z)
            if point not in points:points.append(point)
            row.append(points.index(point))
        ids.append(row)
    faces=[(tuple(v for row in ids for v in row[:2]),BASE)]
    for i,(a,b,l,m,hl,hr,wl,wr) in enumerate(ids):
        c,_,p,_,_,_,ww,_=ids[(i+1)%4]
        for tri in [(a,l,hl),(b,m,hr),(hl,l,wl),(hr,m,wr)]:
            faces.append((tri,(3,3,3)))
        if opened:
            faces.append(((a,b,hr,hl),(3,3,6,6)))
            faces.append(((hl,hr,wr,wl),(4,)*4))
        else:
            faces.append(((a,b,hl),(3,3,3)))
        faces.append(((b,m,p,c),(4,)*4))
        faces.append(((m,p,ww,wr),(6,6,3,3)))
    cap=tuple(dict.fromkeys(v for row in ids for v in row[-2:]))
    faces.append((cap,(len(cap),)*len(cap)))
    key=code(faces)
    assert nonfamily(faces)
    assert fingerprint(verified_code(points,faces,angles_for(faces)))==key
    return dict(models={key:dict(faces=faces,vertices=[[exact_expression(a) for a in p] for p in points])},
                y_polynomial_ascending=POLY,fold_cosines=list(map(lambda z:float(ball(z)),(x,y))))

if __name__=='__main__':
    with ctx.workprec(224):
        for opened in (False,True):
            result=realize(opened)
            name='square-opened' if opened else 'square'
            save(OUT/f'parquet-c8-dimer-{name}.json.gz',result)
            print(result['fold_cosines'],list(result['models']))
