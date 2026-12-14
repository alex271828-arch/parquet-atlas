"""Exact aggregate incidence tests for a new six-pentagon body.

Every vertex class records the cyclic list of its entire incident face words,
each read out along the entering edge. The Z outer catalogue supplies these
classes at vertices touching a trapezoid. Other classes are directly finite.
A P belt accounts for every one of its five vertex classes after projection
to angle labels. A Z first layer accounts for every one of its four full
classes as well as its neighbors of each kind. Every edge signature occurs
in equal numbers at its two ends, with the appropriate opposite reading.
These are necessary conditions and need not construct a hull.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import json
import time
import z3

from parquet_host_frontier import dependencies
from parquet_six_pentagon_vertex_bounds import ROOT
from parquet_small_z_disk_partners import trace
from parquet_small_z_exterior_partners import orientations
from parquet_small_z_short_chain import patch

P=(5,)*5
R=(4,)*4
T=(3,)*3
A=(3,6,3,6)
Z=(6,6,3,3)
ANGLE={3:60,4:90,5:108,6:120}


def flip(w):
    return w[:1]+w[:0:-1]


def rotations(seq):
    return tuple(seq[i:]+seq[:i] for i in range(len(seq)))


def necklaces(seq):
    return min(*rotations(seq),*rotations(seq[::-1]))


def star(seq):
    return min(*rotations(seq),*rotations(tuple(flip(q) for q in reversed(seq))))


def face_kind(w):
    if w==T: return 'T'
    if w==R: return 'R'
    if w==P: return 'P'
    return 'A' if w[0]==w[2] else 'Z'


def ends(S):
    result=Counter()
    for a,b in zip(S,S[1:]+S[:1]):
        here=tuple(sorted((flip(a),b)))
        there=tuple(sorted(w[1::-1]+w[:1:-1] for w in here))
        if here==there: continue
        key=min(here,there)
        result[key] += 1 if here==key else -1
    return result


def z_data(r,w):
    fs=patch(r,w)
    j,marks=next(trace(fs))
    assert j==0
    all_readings=[]
    for vs,reading in zip(orientations(*fs[0]),marks):
        group=[]
        for k,(head,tail,closed) in enumerate(reading):
            assert closed and not tail
            seq=Z[k:]+Z[:k]
            group.append(star((seq,*head)))
        all_readings.append(Counter(group))
    assert all_readings[0]==all_readings[1]
    return all_readings[0], Counter(face_kind(w) for _,w in fs[1:])


def add_terms(terms):
    return z3.Sum(terms) if terms else 0


class Incidences:
    def __init__(self,pentagon_covered=False, degree5=None):
        self.s=z3.SolverFor('QF_LIA')
        rings=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
        Prings={k:tuple(map(tuple,b['fans'])) for k,b in rings.items()
                if 'open' in b['closure_status'] and k not in ('Q932','H381')}
        if degree5 is not None:
            Prings={k:r for k,r in Prings.items() if sum(len(f)==4 for f in r)<=degree5-5}
        necessary = dependencies()[0]
        Zr={key:z_data(*key) for key in sorted(necessary)}
        anglePs={k:Counter(necklaces((5,)+fan) for fan in r) for k,r in Prings.items()}
        valid_angles=set().union(*(c.keys() for c in anglePs.values()))
        def physical(star):
            n=sum(q==P for q in star)
            return ((not pentagon_covered or n) and
                    (not n or necklaces(tuple(w[0] for w in star)) in valid_angles) and
                    (len(star)!=5 or degree5!=6 or n))
        Zr={key:val for key,val in Zr.items() if all(physical(S) for S in val[0])}
        all_stars=set().union(*(c.keys() for c,_ in Zr.values())) if Zr else set()
        for length in (3,4,5):
            for sequence in product([P,R,T,A,A[1:]+A[:1]],repeat=length):
                if sum(ANGLE[w[0]] for w in sequence)<360 and physical(sequence):
                    all_stars.add(star(sequence))
        self.vs={S:z3.Int('v'+str(i)) for i,S in enumerate(sorted(all_stars))}
        self.zs={k:z3.Int('z'+str(i)) for i,k in enumerate(Zr)}
        self.ps={k:z3.Int(k) for k in Prings}
        for x in [*self.ps.values(),*self.zs.values(),*self.vs.values()]:
            self.s.add(x>=0)
        self.n=z3.Int('n')
        self.z=z3.Int('z')
        self.d5=z3.Int('degree5')
        self.s.add(self.n==add_terms(list(self.vs.values())),self.n<=42,
                   self.z==add_terms(list(self.zs.values())),self.z>=2,
                   add_terms(list(self.ps.values()))==6,
                   self.d5==add_terms([v for S,v in self.vs.items() if len(S)==5]),
                   self.d5>=6)
        if degree5 is not None:self.s.add(self.d5==degree5)
        for S,v in self.vs.items():
            z_at=sum(face_kind(q)=='Z' for q in S)
            if z_at:self.s.add(z_at*v==add_terms([x*Zr[k][0][S] for k,x in self.zs.items() if S in Zr[k][0]]))
        for angles in valid_angles:
            p=angles.count(5)
            self.s.add(add_terms([x*anglePs[k][angles] for k,x in self.ps.items() if angles in anglePs[k]])==
                    p*add_terms([v for S,v in self.vs.items() if necklaces(tuple(w[0] for w in S))==angles]))
        # Multiplicities of all other incident kinds yield the facet census.
        self.faces={'P':6,'Z':self.z}
        for kind,arity in [('T',3),('R',4),('A',4)]:
            f=self.faces[kind]=z3.Int('faces'+kind)
            self.s.add(arity*f==add_terms([v*q for S,v in self.vs.items()
                  if (q:=sum(face_kind(w)==kind for w in S))]))
        # Each parallelogram A has two obtuse corners.
        self.s.add(2*self.faces['A']==add_terms(
            [v*q for S,v in self.vs.items()
             if (q:=sum(face_kind(w)=='A' and w[0]==6 for w in S))]))
        self.s.add(self.faces['T']+2*(self.faces['R']+self.faces['A']+self.z)==2*self.n-22)
        es={S:ends(S) for S in all_stars}
        for edge_type in set().union(*(c.keys() for c in es.values())):
            self.s.add(add_terms([v*es[S][edge_type] for S,v in self.vs.items() if es[S][edge_type]])==0)
        # A facet in a marked first layer appears only once in its ring.
        for k,x in self.zs.items():
            neighbors=Zr[k][1]
            self.s.add(z3.Implies(x>0,z3.And(*[self.faces[f]>=num+int(f=='Z')
                                                 for f,num in neighbors.items()])))

    def check(self,timeout,extra):
        self.s.set(timeout=timeout)
        start=time.perf_counter()
        status=self.s.check(*extra)
        out={'status':str(status),'seconds':round(time.perf_counter()-start,3)}
        if status==z3.sat:
            m=self.s.model()
            out.update(n=m.eval(self.n).as_long(),z=m.eval(self.z).as_long(),
                       degree5=m.eval(self.d5).as_long())
        return out


def order_bounds(timeout):
    """Return the largest feasible aggregate count at each order."""
    result = {}
    for covered, orders in [(False, range(21, 43)), (True, range(23, 31))]:
        model = Incidences(covered)
        rows = []
        for n in orders:
            # The finite corner-count proof gives unconditional ceilings.
            for ceiling in range(8 if covered else 15, 1, -1):
                check = model.check(timeout, [model.n == n, model.z >= ceiling])
                if check['status'] == 'unknown':
                    raise RuntimeError(f'Incomplete incidence decision at n={n}, z>={ceiling}')
                if check['status'] == 'sat':
                    assert check['z'] == ceiling
                    break
            rows.append({'n': n, 'maximum_z': ceiling if check['status']=='sat' else None})
        result['pentagon_covered' if covered else 'all'] = rows
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--covered',action='store_true')
    parser.add_argument('--degree5',type=int)
    parser.add_argument('--n',type=int)
    parser.add_argument('--z',type=int)
    parser.add_argument('--ms',type=int,default=10000)
    parser.add_argument('--order-bounds',type=Path)
    a=parser.parse_args()
    if a.order_bounds:
        result=order_bounds(a.ms)
        a.order_bounds.write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(result))
        return
    model=Incidences(a.covered,a.degree5)
    checks=[]
    if a.n:checks.append(model.n==a.n)
    if a.z:checks.append(model.z==a.z)
    print(json.dumps(dict(stars=len(model.vs),pentagon_belts=len(model.ps),
                          trapezoid_words=len(model.zs),**model.check(a.ms,checks))))


if __name__=='__main__':
    main()
