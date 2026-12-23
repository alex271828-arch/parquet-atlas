"""Check the remaining free regular-pentagon hinge on newly isolated arm intersections."""
import argparse,json
from collections import Counter
from pathlib import Path
from flint import arb,ctx
from lift import evaluate,add,sub,dot,mul,cross
from search import digest

def outer(P,R,B,C):
    # 4=P,7=R,8=B,13=C. At a root of the first arm |R-P|=1.
    E=sub(R,P);L=sub(B,P);T=sub(C,R)
    c=(arb(5).sqrt()-1)/4;s=(1-c*c).sqrt()
    p=dot(L,E);q=dot(T,E);l2=dot(L,L);r2=dot(T,T)
    a=l2-p*p;b=dot(L,T)-p*q;d=r2-q*q
    k=(l2+2*c*p)/(2*s);h=(r2-2*c*q)/(2*s)
    det=(a*d-b*b)-(d*k*k-2*b*k*h+a*h*h)
    for i,z in enumerate([a-k*k,d-h*h,a*d-b*b]):
        if z<0:return 'negative principal minor',i,z
    if det.is_finite() and not det.contains(0):return 'determinant separated',3,det
    return 'open',-1,det

def main(a):
    raw=a.source.read_bytes();d=json.loads(raw);res=[];pos=[]
    for row in d['roots']:
        pr=row['local_isolation']
        if pr is None:continue
        box=[arb(x)+arb(0,arb((1,-pr['radius_power']))) for x in pr['center']]
        X=evaluate(*box,row['charts'],row['signs'],rational=True,geometry=True)
        status,i,z=outer(X['p4'],X['p7'],X['a8'],X['f13'])
        res.append(dict(source_index=len(pos),status=status,predicate=i,range=str(z)))
        pos.append((row['charts'],box))
    # distinct compact pairs, counting orbits under reflection. An interval intersecting
    # a seam or a coordinate mirror remains outside this guaranteed lower bound.
    distinct=[];witness=[]
    for i,(charts,box) in enumerate(pos):
        if any(not abs(v)<1 for v in box) or box[0].contains(0):continue
        if box[0]<0:box=[-x for x in box]
        if any(charts==other and all(x.overlaps(y) for x,y in zip(box,pair)) for other,pair in distinct):continue
        distinct.append((charts,box));witness.append(i)
    ctrlraw=a.catalog.read_bytes();catalog=json.loads(ctrlraw)
    checks=[]
    for r in catalog['rows']:
        if r['status']!='proper_disk_no_extension':continue
        X={int(k):[arb(v) for v in p] for k,p in r['original_label_coordinates'].items()}
        roles=d['model']['roles']
        t,i,z=outer(*(X[roles[k]] for k in ['left','right','b','tip']))
        if t!='open':raise ArithmeticError('Catalog disk excluded by its own pentagon')
        checks.append(dict(index=r['catalog_index'],range=str(z)))
    result=dict(scope='Tests only the known transverse arm intersections; any excluded root fails a necessary metric condition for adding the free regular pentagon.',source_sha256=digest(raw),catalog_sha256=digest(ctrlraw),
                locally_isolated=len(res),disjoint_fold_pairs_up_to_reflection=len(distinct),representative_indices=witness,dispositions=dict(Counter(r['status'] for r in res)),positive_controls=checks,rows=res)
    with a.out.open('x') as f:json.dump(result,f,separators=(',',':'))
    print(len(res),len(distinct),result['dispositions'],len(checks))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('catalog',type=Path);p.add_argument('out',type=Path)
    with ctx.workprec(160):main(p.parse_args())
