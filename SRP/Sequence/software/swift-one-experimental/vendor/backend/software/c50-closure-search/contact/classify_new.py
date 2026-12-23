"""Reconstruct disk candidates separated from the old angular catalog in the new chart."""
import argparse,json,sys
from itertools import combinations
from flint import arb,ctx
from pathlib import Path
from search import digest,OUT
from lift import evaluate,add,mul,dot,sub,cross,dist
from disk import equations
import probe
sys.path.insert(0,str(OUT/'srp-island-realizer-v6'))
from srp_exact.geometry import generic_interior_intersection

def full(X,roles,sg,faces):
    one=arb(1);phi=(arb(5).sqrt()+1)/2;cos=(phi-1)/2;sin=(1-cos*cos).sqrt()
    E=sub(X['p7'],X['p4']);l=sub(X['a8'],X['p4']);p=dot(l,E);a=sub(l,mul(p,E));k=(1+2*cos*p)/(2*sin)
    d=1-p*p;disc=d-k*k
    if not d>0 or not disc>0:raise ValueError('Unseparated final hinge')
    n=mul(1/d,add(mul(k,a),mul(sg*disc.sqrt(),cross(E,a))))
    mapping={'hub':'u0','middle':'m1','a':'a2','r':'r3','left':'p4','e':'e5','p':'p6','right':'p7','b':'a8','q':'q11','contact2':'o12','tip':'f13','y':'y18','x':'x19','z':'z25','d':'d26'}
    P={roles[k]:X[z] for k,z in mapping.items()}
    P[roles['o']]=(arb(0),)*3;P[roles['f']]=((1-phi)/2,(1-((1-phi)/2)**2).sqrt(),arb(0))
    f=next(f for f in faces if len(f)==5 and roles['left'] in f and roles['right'] in f);i=f.index(roles['left']);step=1 if f[(i+1)%5]==roles['right'] else -1
    u,v,w=[f[(i+j*step)%5] for j in (2,3,4)]
    P[u]=add(X['p7'],add(mul(cos,E),mul(sin,n)));P[w]=add(X['p4'],add(mul(-cos,E),mul(sin,n)))
    P[v]=add(P[u],sub(mul(2*cos,sub(P[u],X['p7'])),E))
    return P

def main(a):
    raw=a.input.read_bytes();fs=json.loads(raw)['faces'];data=a.probes.read_bytes();d=json.loads(data);m=d['model']['roles']
    if d['face_sha256']!=digest(raw):raise ValueError('Face mismatch')
    result=[];probe.evaluate=equations
    for idx,r in enumerate(d['rows']):
        if not r.get('new_representative'):continue
        tighter=probe.prove(list(map(arb,r['certificate']['center'])),r['charts'],r['signs'],[85])
        if not tighter:raise ValueError('New root needs refinement')
        z=[arb(x)+arb(0,arb((1,-85))) for x in tighter['center']]
        X=evaluate(*z,r['charts'],r['signs'],rational=True,geometry=True,disk=True);P=full(X,m,r['signs'][6],fs)
        ff=[f for f in fs if set(f)<=P.keys()]
        if len(ff)!=21:raise ValueError('Expected induced disk')
        ph2=(3+arb(5).sqrt())/2
        for face in ff:
            for j,x in enumerate(face):
                for k,y in enumerate(face[:j]):
                    goal=1 if min(j-k,len(face)+k-j)==1 else ph2
                    if not (dist(P[x],P[y])-goal).contains(0):raise ValueError(('missed face',face,x,y))
        hit=None
        for i,j in combinations(range(len(ff)),2):
            w=generic_interior_intersection(P,ff[i],ff[j])
            if w:hit=dict(faces=[ff[i],ff[j]],witness=w);break
        result.append(dict(index=idx,isolation=tighter,compact=z[1].str(30),includes_support_collapse=z[1].contains(0),crossing=hit,coordinates={k:[str(p) for p in q] for k,q in P.items()}))
    with a.out.open('x') as f:json.dump(dict(scope='Isolated new chart placements; a root with an angular interval containing zero is not proved separated from 6=10. Complete argument uses equations, not numerical chord check.',source_sha256=digest(data),rows=result),f)
    print('new',len(result),'crossing',sum(bool(x['crossing']) for x in result),'includes 6=10',sum(x['includes_support_collapse'] for x in result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('probes',type=Path);p.add_argument('out',type=Path)
    with ctx.workprec(240):main(p.parse_args())
