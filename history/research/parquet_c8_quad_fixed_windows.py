"""Two exact dimer pins and their neighborhoods, by growing the exposed ring."""
from flint import arb,ctx
from parquet_c8_quad_dimer import F,options,ends
from parquet_c8_quad_tzt import cos,sin,root,dot,sub
from parquet_c8_quad import c,s,REAL,D,domain
from parquet_hp_window import boundary_transfer
from parquet_hp_outer import ball
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT

def cosine_pin(label):
    g=(1-4*((1-c(label))/2).sqrt())/3
    y=(s(3)**2*g+c(3)**2)/s(8)
    return boundary_transfer(8,D[::-1],y),y

def equation(x,y,c8,s8,s3):
    # Reflected corner triangle rays u,u' at H differ only in the first
    # coordinate. The new ray w bisecting the two 60 degree sectors
    # has w_x=0. At the rectangle station the third ray of that face
    # points along w-u. Its scalar product with r=(c8,s8,0) equals c8.
    h=x*0+1
    h=h/2
    sx=(1-x*x).sqrt();sy=(1-y*y).sqrt()
    ux=s8*y-h;uy=-c8*y-s3*x;uz=sy-s3*sx
    wy=(c8+c8*ux+s8*uy)/s8
    p=h-uy*wy
    return p*p-uz*uz*(1-wy*wy)

def derivative(x,y):
    h=arb(1)/2
    c8,s8,s3=cos(8),sin(8),sin(3)
    sx,sy=root(1-x*x),root(1-y*y)
    # Differentiate H.L=1/2 to obtain dy/dx on the physical branch.
    gx=-c8*y*s3-s3*x*sy/sx
    gy=s8*h-c8*x*s3-s3*sx*y/sy
    assert not gy.contains(0)
    yp=-gx/gy
    ux,uy,uz=s8*y-h,-c8*y-s3*x,sy-s3*sx
    dx,dy,dz=s8*yp,-c8*yp-s3,-y*yp/sy+s3*x/sx
    wy=(c8+c8*ux+s8*uy)/s8
    dw=c8*dx/s8+dy
    p=h-uy*wy
    return -2*p*(dy*wy+uy*dw)-2*uz*dz*(1-wy*wy)+2*uz*uz*wy*dw

def certify():
    pin_data=load(OUT/'parquet-c8-dimer-one-sector.json')['TTT']
    results=[]
    for i,label in ((9173,5),(31306,6)):
        n=524288
        rows=options(i,n,True)
        assert len(rows)==1
        st,p,q,l,r=rows[0]
        assert st=='TTT' and p==q
        fixed_x,fixed_y=cosine_pin(label)
        lo,hi=domain(D)
        t=(fixed_x-lo)/(hi-lo)
        assert REAL.lt(i,t*n) and REAL.lt(t*n,i+1)
        if label==6:
            assert p.left_sector==p.right_sector==6
            # Two 120 degree sectors cannot fit above the three triangles.
            lock='single hexagonal sector at the triangular apex'
        else:
            assert (p.left_neighbor,p.left_sector,p.right_sector,p.right_neighbor)==(3,3,3,3)
            assert len(l)==len(r)==1 and l[0][0]==r[0][0]==8 and l[0][2]==r[0][2]=='one'
            x,y=[a.union(b) for a,b in zip(ends(F(i,n)),ends(F(i+1,n)))]
            h=(sin(8)*y-arb(1)/4)/(arb(3)/4)
            assert not (1-2*(arb(1)/4-3*h/4)**2).overlaps(cos(3))
            assert s(8)*fixed_y != REAL(1)/2 and not (sin(8)*y-arb(1)/2).contains(0)
            d=derivative(x,y)
            assert not d.contains(0)
            assert equation(fixed_x,fixed_y,c(8),s(8),s(3))==0
            lock='single octagon sector at the rectangle, unique zero by the derivative sign'
        rec=next(z for z in pin_data if z['label']==label)
        assert rec['remaining_station']=='TTT' and not rec['models']
        assert not rec['forward'].get('pending') and not rec['forward'].get('rerooted') and not rec['forward'].get('inverse')
        results.append(dict(box=[i,n],label=label,lock=lock,exact_forward=rec['forward'],
                            derivative=str(d) if label==5 else None))
    return results

if __name__=='__main__':
    with ctx.workprec(192): data=certify()
    save(OUT/'parquet-c8-dimer-fixed-windows.json',data)
    print(data)
