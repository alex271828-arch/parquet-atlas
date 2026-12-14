"""The common square/triangle-panel fold in the last all-dimer window."""
from flint import ctx,fmpq,fmpq_mpoly_ctx,fmpq_poly,fmpz_poly
from parquet_c8_quad import D,SEED,REAL,_frames,first_disk,encode,domain,fold_id,c,s
from parquet_c8_quad_dimer import F,ends
from parquet_c8_quad_tzt import sin,cos,root
from parquet_hp_window import boundary_transfer
from parquet_hp_outer import ball
from parquet_sixty_q27_exact_read import read_exact
from parquet_c16_direct_caps import bracelets
from parquet_c8_anchored import trace
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

def isolant():
    # p=s3*x, b=s8*y, d=sqrt(2), w_y = 1/2-p-d/2 for the single 6.
    R=fmpq_mpoly_ctx.get(('p','b','d'))
    p,b,d=R.gens();h=fmpq(1,2)
    G=(3*h*h-p*p)*(1-2*b*b)-(h-(h+p)*b)**2
    ux,uy=b-h,b-p
    wy=h-p-h*d
    E=(h-uy*wy)**2-(1-ux*ux-uy*uy)*(1-wy*wy)
    univ=E.resultant(G,'b').resultant(d*d-2,'d')
    values=univ.to_dict()
    assert all(not any(e[1:]) for e in values)
    poly=fmpq_poly([values.get((i,0,0),0) for i in range(univ.degrees()[0]+1)]).numer()
    lower=ends(F(26916,524288))[0]*sin(3)
    upper=ends(F(26922,524288))[0]*sin(3)
    found=[]
    factors=[]
    for fac,_ in poly.factor()[1]:
        factors.append(list(map(int,fac.coeffs())))
        for z,_ in fac.complex_roots():
            if not z.imag.is_zero() or z.real<lower or z.real>upper:continue
            assert z.real>lower and z.real<upper
            co=','.join(map(str,fac.coeffs()));near=str(float(z.real))
            pp=read_exact(f"PolynomialRootNearest(List({co}),Decimal('{near}'))")
            found.append(pp)
    assert len(found)==1
    pp=found[0]
    xx=pp/s(3);yy=boundary_transfer(8,D,xx);bb=s(8)*yy
    w=REAL(1)/2-pp-REAL(2).sqrt()/2
    ux,uy=bb-REAL(1)/2,bb-pp
    assert (REAL(1)/2-uy*w)**2==(1-ux*ux-uy*uy)*(1-w*w)
    return xx,yy,dict(factors=factors,root_parameter=float(ball(pp)),fold=float(ball(xx)),
                      domain=[26916,26922,524288])

def run(word=None):
    x,y,pin=isolant()
    if word is None:return pin
    T=(3,3,3); Z=(3,3,6,6);R=(4,)*4
    ring=(D,D[::-1])*4
    fr=_frames(ring,tuple(map(fold_id,(y,x)*4)),SEED)
    e=tuple(w for j in word for w in (R,T if j=='T' else Z))
    fs=encode(first_disk(dict(edge_words=e,corner_words=(T,)*8),fr,SEED))
    f,m,free=trace(fs,False,5000)
    b,mm,ff=trace(fs,True,5000)
    assert not f['pending'] and not b['pending'] and not ff and not free
    assert m.keys()==mm.keys()
    return dict(word=word,forward=f,reverse=b,models=m)

if __name__=='__main__':
    from sys import argv
    w=argv[1] if len(argv)>1 else None
    with ctx.workprec(224):data=run(w)
    save(OUT/f'parquet-c8-dimer-square-{w or "pin"}.json.gz',data)
    print(data.keys(),str({k:v for k,v in data.items() if k!='models'})[:1300],len(data.get('models',{})),flush=True)
