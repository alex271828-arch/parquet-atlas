"""Tree dissymmetry with a two-bit state at each point contact.

In cyclic pentagon order record whether the preceding and following
corners are point contacts too. At a join, the preceding bit of one
pentagon and following bit of the other cannot both be set. Otherwise
a boundary circuit contains three consecutive forced 60-degree gaps.
A forest has no three-edge boundary circuit. A mirror swaps the bits.
"""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
from math import comb
import json
from contacts_trees import Series,MAX_Q,MAX_P

one=Series({(0,0):1})
x=Series({(1,0):1})
y=Series({(0,1):1})
states=list(product(range(2),repeat=2))

def ok(a,b):
    return not (a[0]*b[1] or a[1]*b[0])

# A port is either a singleton point slot or two adjacent side slots.
def patterns(mode):
    occupying={'point':{0},'side':{0,1},'root':set()}[mode]
    def rec(left,ports):
        if not left:
            yield frozenset(ports)
            return
        i=min(left)
        yield from rec(left-{i},ports)
        yield from rec(left-{i},ports+[(i,)])
        for j in [(i-1)%5,(i+1)%5]:
            if j in left:
                yield from rec(left-{i,j},ports+[tuple(sorted((i,j)))])
    yield from rec(set(range(5))-occupying,[])


def evaluate(mode,matching,sym):
    points={a[0] for a in matching if len(a)==1}
    if mode=='point':
        points.add(0)
    def flags(i):
        return int((i-1)%5 in points),int((i+1)%5 in points)
    root=flags(0) if mode=='point' else None
    def image(a):
        return tuple(sorted(((1 if mode=='side' else 0)-j)%5 for j in a))
    if sym and any(image(a) not in matching for a in matching):
        return
    factors=[]
    for a in sorted(matching):
        if sym and image(a)<a:
            continue
        m=0 if not sym else 1 if image(a)==a else 2
        factors.append((flags(a[0]) if len(a)==1 else None,m))
    return root,factors


def weighted():
    arrangements={}
    for mode in ['point','side','root']:
        for sym in [0,1]:
            arrangements[mode,sym]=[v for p in patterns(mode) if (v:=evaluate(mode,p,sym))]
    B=[{a:Series() for a in states} for _ in range(2)]
    E=[Series(),Series()]
    for _ in range(MAX_P+1):
        # Weights of point children admitted at the indicated parent flags.
        choices={}
        for s in (0,1):
            for a in states:
                choices[a,s]=x*sum((B[s][b] for b in states if ok(a,b)),Series())
            choices[None,s]=x*x*E[s]
        for a in states+[None]:
            choices[a,2]=choices[a,0].repeat(2)
        def place(mode,s):
            result={a:Series() for a in (states if mode=='point' else [None])}
            for root,factors in arrangements[mode,s]:
                value=y
                for f in factors:
                    value=value*choices[f]
                result[root]=result[root]+value
            return result
        B=[place('point',s) for s in (0,1)]
        E=[place('side',s)[None] for s in (0,1)]
    U=[]
    for s in (0,1):
        R=place('root',s)[None]
        if not s:
            # A nontrivial rotation leaves only five empty slots or
            # five copies of one compatible point branch.
            R=(R+y*(one+choices[(1,1),0].repeat(5))*4)//5
        directed=sum((B[s][a]*choices[a,s] for a in states),Series())+E[s]*choices[None,s]
        # A flipped edge joins two identical planted branches in the
        # oriented census. For the mirrored census they are reflections.
        flip=sum((B[0][a].repeat(2) for a in states if ok(a,a[::-1] if s else a)),Series())
        U.append(R-((directed-x*flip-x*x*E[0].repeat(2))//2))
    return U


def forests():
    U,u=weighted()
    def mult(q,n,c):
        out=Series(one)
        for j in range(1,MAX_P//n+1):
            if q*j<=MAX_Q:
                out[q*j,n*j]=comb(c+j-1,j)
        return out
    all_maps=fixed=one
    for (q,n),c in U.items():
        d=u[q,n]
        assert 0<=d<=c and (c-d)%2==0
        all_maps=all_maps*mult(q,n,c)
        fixed=fixed*mult(q,n,d)*mult(q*2,n*2,(c-d)//2)
    return [dict(V=60-q,oriented=all_maps[q,12],mirror_fixed=fixed[q,12],
                 reflection_classes=(all_maps[q,12]+fixed[q,12])//2)
            for q in range(MAX_Q+1)]


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--compare',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    rows=forests()
    if a.compare:
        for c in json.loads(a.compare.read_text())['counts']:
            if c['case']=='P12':
                assert rows[60-c['V']]['reflection_classes']==c['forest_survives_point_test']
                assert rows[60-c['V']]['mirror_fixed']==c['forest_surviving_mirror_fixed']
    doc=dict(case='P12, R=0, contact forests after the consecutive point test',counts=rows,
             total=sum(r['reflection_classes'] for r in rows))
    print(doc)
    if a.output:
        a.output.write_text(json.dumps(doc,indent=2)+'\n')
