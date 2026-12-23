"""Refine unresolved isolated pairs and test the reflected arm of the same strip."""
import argparse,json
from collections import Counter
from pathlib import Path
from itertools import product
from flint import arb,ctx
from lift import *
from probe import prove
from post import outer
from search import digest
def classify(X):
    st,j,z=outer(X['p4'],X['p7'],X['a8'],X['f13'])
    if st!='open':return 'left-free-hinge',str(z)
    a,b,c,d,e=X['p31'],X['p27'],X['z25'],X['p28'],X['y18']
    half=arb(1)/2
    def choices(origin,u,v):
        p,q=sub(u,origin),sub(v,origin);g=dot(p,q)
        if 1+2*g<0:return []
        if not (1-g*g)>0:raise ValueError
        return [add(origin,ray(p,q,half,half,sg)) for sg in (-1,1)]
    try:
        for m in choices(a,b,c):
            for left,right in product(choices(b,m,d),choices(c,m,e)):
                h=dist(left,right)-1
                if h.is_finite() and not h.contains(0):continue
                st,_,z=outer(left,right,d,e)
                if st!='open':continue
                return 'open',None
        return 'opposite-arm',None
    except ValueError:return 'open',None
def main(a):
    raw=a.probes.read_bytes();post=a.post.read_bytes();r=json.loads(raw);p=json.loads(post);assert p['source_sha256']==digest(raw)
    roots=[q for q in r['roots'] if q['local_isolation']];out=[]
    for j,rec in enumerate(p['rows']):
        if rec['status']!='open':continue
        row=roots[j];iso=prove(list(map(arb,row['local_isolation']['center'])),row['charts'],row['signs'],(85,75,65,55))
        if not iso:out.append([j,'open',None,None]);continue
        rad=arb(0,arb((1,-iso['radius_power'])));v=[arb(z)+rad for z in iso['center']]
        old=row['local_isolation'];oldbox=[arb(z)+arb(0,arb((1,-old['radius_power']))) for z in old['center']]
        if not all(x.contains(y) for x,y in zip(oldbox,v)):raise ValueError('Unbound root')
        X=evaluate(*v,row['charts'],row['signs'],rational=True,geometry=True)
        status,why=classify(X);out.append([j,status,why,iso])
    result=dict(scope='Additional necessary actual face constraints at the previously isolated common-pair roots. All conclusions are local.',source_sha256=digest(raw),post_sha256=digest(post),counts=dict(Counter(x[1] for x in out)),rows=out)
    with a.out.open('x') as f:json.dump(result,f)
    print(result['counts'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('probes',type=Path);p.add_argument('post',type=Path);p.add_argument('out',type=Path)
    with ctx.workprec(240):main(p.parse_args())
