"""Integer checks on vertex stars of unknown six-pentagon polyhedra.

A corner token is its face word read from this vertex along the edge to the
next face of the cyclic star. Reflections reverse both orders. Along an edge
the two displayed words at its other endpoint are obtained by the same
involution on each token, starting at position 1 and reading backwards.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
import json

from parquet_six_pentagon_vertex_bounds import ROOT, UNITS, shares
from parquet_small_z_shared_stars import FACE, WORDS_SORT, ID, REV, ZID, corner, view
from parquet_host_frontier import dependencies


P=ID[(5,)*5]
CROSS=tuple(ID[tuple(w[(1-j)%len(w)] for j in range(len(w)))] for w in WORDS_SORT)
LABEL=tuple(w[0] for w in WORDS_SORT)
NONZ=sorted(set(range(len(WORDS_SORT)))-ZID)


@cache
def canonical(star):
    return min(view(star,i,d) for i in range(len(star)) for d in (-1,1))


def vertex_loss(star):
    p=star.count(P)
    s=12-sum(UNITS[LABEL[j]] for j in star)
    return s+p-1


def z_corners(r,code):
    panels=tuple(map(int,code[:4]))
    offset=4
    result=[]
    for i,fan in enumerate(r):
        end=offset+len(fan)-2
        raw=corner(i,panels[i-1],tuple(map(int,code[offset:end])),panels[i])[0]
        result.append(raw)
        offset=end
    assert offset==len(code)
    return result


def pfans(star):
    for i,q in enumerate(star):
        if q==P:
            seq=tuple(LABEL[j] for j in star[i+1:]+star[:i])
            yield min(seq,seq[::-1])


def pports(star):
    for i,k in enumerate(star):
        if k==P:
            for d in (-1,1):
                seq=view(star,i,d)[1:]
                # seq[0] is the face next to P in this order; its side back to
                # the previous face (P) is opposite its token's reading.
                yield tuple(LABEL[j] for j in seq), WORDS_SORT[seq[0]][-1]


def beltports(ring):
    # ring[i] goes from the preceding basal edge to the following one.
    for i,fan in enumerate(ring):
        yield tuple(fan),ring[i-1][-1]
        yield tuple(reversed(fan)),ring[(i+1)%5][0]


def types(delta,rows,allowed):
    if delta<0: raise ValueError(delta)
    rings={k:tuple(tuple(f) for f in x['fans']) for k,x in rows.items()
           if 'open' in x['closure_status'] and x['id']!='H381'}
    rings={k:r for k,r in rings.items() if 30-shares(r)[0]+shares(r)[1]<=6*delta}
    allowed_fans={min(f,f[::-1]) for r in rings.values() for f in r}
    allowed_ports=set().union(*(set(beltports(r)) for r in rings.values()))
    def v_ok(star):
        return (vertex_loss(star)<=delta and all(f in allowed_fans for f in pfans(star))
                and all(f in allowed_ports for f in pports(star)))
    frozen={}
    for k in sorted(allowed):
        stars=tuple(canonical(s) for s in z_corners(*k))
        if sum(vertex_loss(s) for s in stars)<=delta and all(map(v_ok,stars)):
            frozen[k]=stars
    stars={s for row in frozen.values() for s in row}
    for d in (3,4,5):
        for multiset in combinations_with_replacement(NONZ,d):
            s=12-sum(UNITS[LABEL[j]] for j in multiset)
            if s<0 or (not s and not multiset.count(P)) or vertex_loss(multiset)>delta: continue
            for st in set(permutations(multiset)):
                st=canonical(st)
                if v_ok(st):stars.add(st)
    return sorted(stars),rings,frozen


def features(star):
    out=Counter()
    for j,k in enumerate(star):
        # At the point in question identify the unordered pair of words
        # heading along that edge from its endpoint.
        out[tuple(sorted([k,REV[star[(j+1)%len(star)]]]))]+=1
    return out


class Balance:
    def __init__(self,n,rows,allowed):
        self.n=n
        self.stars,self.rings,self.layers=types(42-n,rows,allowed)
        self.columns=[('v',s) for s in self.stars]+[('p',r) for r in self.rings]+[('z',k) for k in self.layers]+[('F',q) for q in ('T','R','A')]
        self.system=defaultdict(Counter)
        self.rhs={}
        self.zcols=[]
        for j,(kind,key) in enumerate(self.columns):
            counts=Counter()
            if kind=='v':
                counts['N']+=1
                counts['lost']+=vertex_loss(key)
                counts['Z',key]-=sum(a in ZID for a in key)
                for q in key:
                    if q==0:counts['T']+=1
                    if q==4:counts['R']+=1
                    if q==2:counts['acute_A']+=1
                    if q==7:counts['obtuse_A']+=1
                for f in pfans(key):counts['P',f]-=1
                for f in pports(key):counts['P-port',f]-=1
                for edge,amount in features(key).items():
                    other=tuple(sorted(CROSS[a] for a in edge))
                    if edge<other:counts['edge',edge]+=amount
                    if edge>other:counts['edge',other]-=amount
            elif kind=='z':
                self.zcols.append(j)
                for s in self.layers[key]:counts['Z',s]+=1
            elif kind=='F':
                if key in ('T','R'):
                    counts[key]-=3 if key=='T' else 4
                else:
                    counts['acute_A']-=2
                    counts['obtuse_A']-=2
            else:
                counts['pentagons']+=1
                for fan in self.rings[key]:counts['P',min(fan,fan[::-1])]+=1
                for f in beltports(self.rings[key]):counts['P-port',f]+=1
            for k,v in counts.items():
                if v:self.system[k][j]=v
        self.rhs.update(N=n,lost=42-n,pentagons=6)

    def solve(self,backend='z3',timeout=30,root=None,zcount=None):
        if backend=='z3':
            import z3
            s=z3.SolverFor('QF_LIA')
            s.set(timeout=int(timeout*1000))
            x=[z3.Int(f'a{j}') for j in range(len(self.columns))]
            for j,(kind,k) in enumerate(self.columns):
                s.add(x[j]>=0,x[j]<=(6 if kind=='p' else self.n if kind=='v' else 2*self.n))
            for key,row in self.system.items():
                s.add(z3.Sum([a*x[j] for j,a in row.items()])==self.rhs.get(key,0))
            s.add(z3.Sum([x[j] for j in self.zcols])>=2)
            if zcount is not None:s.add(z3.Sum([x[j] for j in self.zcols])==zcount)
            if root is not None:
                s.add(x[self.columns.index(('z',root))]>=1)
            res=s.check()
            if res!=z3.sat:return str(res),None
            return str(res),[s.model().eval(v).as_long() for v in x]
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import csc_matrix
        items=tuple(self.system.items())
        mat=np.zeros((len(items)+1+(root is not None),len(self.columns)))
        rhs=[]
        for i,(key,row) in enumerate(items):
            for j,a in row.items():mat[i,j]=a
            rhs.append(self.rhs.get(key,0))
        rhs.append(2 if zcount is None else zcount)
        mat[len(items),self.zcols]=1
        if root is not None:
            mat[-1,self.columns.index(('z',root))]=1
            rhs.append(1)
        hi=rhs[:len(items)]+[np.inf if zcount is None else zcount]+([np.inf] if root is not None else [])
        result=milp(np.zeros(len(self.columns)),integrality=np.ones(len(self.columns)) if backend=='milp' else None,
                    bounds=Bounds(np.zeros(len(self.columns)),np.array([6 if kind=="p" else self.n if kind=="v" else 2*self.n for kind,_ in self.columns])),
                    constraints=LinearConstraint(csc_matrix(mat),rhs,hi),options={'time_limit':timeout})
        if result.x is None:return ('infeasible' if result.status==2 else 'timeout'),None
        return 'feasible',result.x


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int,nargs='?',default=42)
    parser.add_argument('--backend',default='z3',choices=('z3','lp','milp'))
    parser.add_argument('--zcount',type=int)
    parser.add_argument('--seconds',type=float,default=40)
    args=parser.parse_args()
    allowed,_,_=dependencies()
    rows=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
    b=Balance(args.n,rows,allowed)
    print('vertices, pentagon belts, trapezoid words, balance equations:',len(b.stars),len(b.rings),len(b.layers),len(b.system),flush=True)
    res,x=b.solve(args.backend,args.seconds,zcount=args.zcount)
    print(res)
    if x is not None:print([(v,round(a,2)) for v,a in zip(b.columns,x) if a>1e-7])


if __name__=='__main__':main()
