"""Check H82 two-layer disk witnesses directly using their stored exact edge lengths.

Run from the project root:
    python3 research/parquet_c5_h82_outer_collar_check.py
The two coordinates (p,q)/d of a length mean (p + q*phi)/d.
"""
import csv
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path


OUT = Path(__file__).resolve().parents[1] / 'output'
ANGLE = {3:60, 4:90, 5:108, 6:120}
WORDS = { (3,)*3, (5,)*5, (4,)*4 }
for base in [(3,6,3,6), (3,3,6,6)]:
    for i in range(4):
        WORDS.add(base[i:] + base[:i])


def edge(a,b):
    return (a,b) if a < b else (b,a)


@lru_cache(None)
def field(p,q,d):
    assert d>0
    # 2*(p+q*phi) = 2*p + q + q*sqrt(5).
    t=2*p+q
    if q>=0 and t>=0:
        assert q or t
    elif q<=0 and t<=0:
        raise ValueError('nonpositive edge')
    elif t>0:
        assert t*t>5*q*q
    else:
        assert 5*q*q>t*t
    return Fraction(p,d),Fraction(q,d)


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def subtract(a,b):
    return a[0]-b[0],a[1]-b[1]


def tau(a):
    # Multiplication by phi-1.
    return a[1]-a[0],a[0]


def face_closure(word, side):
    if len(word)==5:
        u,v,w,x,y=side
        assert subtract(u,w)==tau(subtract(x,y))
        assert subtract(v,y)==tau(subtract(x,w))
    elif len(word)==3:
        assert len(set(side))==1
    elif word[0]==word[2]:
        assert side[0]==side[2] and side[1]==side[3]
    else:
        i=next(i for i in range(4) if word[i]==word[(i+1)%4]==3)
        assert side[(i+1)%4]==side[(i-1)%4]
        assert side[i]==add(side[(i+2)%4],side[(i+1)%4])


def check(data):
    faces=data['faces']
    root=faces[0][0]
    assert len(root)==5
    assert faces[0][1]==[5]*5
    old=set(v for f,_ in faces[:16] for v in f)
    edges, previous = defaultdict(list),defaultdict(dict)
    sectors=defaultdict(list)
    pairs=set()
    measured=data['lengths']
    sides={edge(a,b):field(p,q,d) for a,b,p,q,d in measured}
    assert len(measured)==len(sides)
    triples=[]
    for i,v in enumerate(root):
        indices=(i+1,6+2*i,7+2*i)
        assert set(root).intersection(faces[i+1][0])=={v,root[(i+1)%5]}
        assert all(set(root).intersection(faces[f][0])=={v} for f in indices[1:])
        triples.append(''.join('T' if len(faces[f][0])==3 else 'Q' for f in indices))
    assert ' '.join(triples)==data['shape']
    forced = [len(faces[1+i][0])==3 and faces[7+2*i][1][-1]==6
              and faces[6+2*((i+1)%5)][1][1]==6 for i in range(5)]
    assert all(not (forced[i] and forced[(i+1)%5]) for i in range(5))
    for idx,(f,w) in enumerate(faces):
        assert tuple(w) in WORDS and len(w)==len(f)==len(set(f))
        face_edges={edge(a,b) for a,b in zip(f,f[1:]+f[:1])}
        # Every vertex pair common to two different faces must be a shared edge.
        for a,b in combinations(f,2):
            pair=edge(a,b)
            if pair in pairs: assert pair in face_edges
            if pair not in face_edges: assert pair not in edges
            pairs.add(pair)
        if idx>=16:
            assert old.intersection(f)
        for i,a in enumerate(f):
            b=f[(i+1)%len(f)]
            assert b not in previous[a]
            previous[a][b]=f[i-1]
            sectors[a].append(ANGLE[w[i]])
            edges[edge(a,b)].append((a,b))
        face_closure(w,[sides[edge(a,b)] for a,b in zip(f,f[1:]+f[:1])])
    assert set(edges)==set(sides)
    # A common vertex pair cannot be a diagonal of one face and an edge of another.
    for f,_ in faces:
        for i,j in combinations(range(len(f)),2):
            if (i-j)%len(f) not in (1,len(f)-1): assert edge(f[i],f[j]) not in edges
    rim={}
    for records in edges.values():
        if len(records)==2:
            assert records[0]==records[1][::-1]
        else:
            assert len(records)==1
            a,b=records[0]
            assert a not in rim and a not in old and b not in old
            rim[a]=b
    assert len(rim)>=3 and set(rim.values())==set(rim)
    v=next(iter(rim));first=v
    for i in range(len(rim)):
        v=rim[v]
        if i<len(rim)-1: assert v!=first
    assert v==first
    for v,fan in previous.items():
        if v in rim:
            seeds=set(fan)-set(fan.values())
            assert len(seeds)==1
            a=next(iter(seeds))
        else:
            assert set(fan)==set(fan.values())
            a=next(iter(fan))
        visited=set()
        while a in fan and a not in visited:
            visited.add(a);a=fan[a]
        assert visited==set(fan)
        angles=sectors[v]
        assert len(angles)<=5 and sum(angles)<360
        if v not in rim:
            assert len(angles)>=3 and 2*max(angles)<sum(angles)
    assert len(previous)-len(edges)+len(faces)==1
    assert all(len(sectors[v])==5 and sorted(sectors[v])==[60,60,60,60,108] for v in root)
    return len(faces)


def main():
    with (OUT/'parquet-c5-h82-triangle-quadrilateral.csv').open() as f:
        expected={r['cyclic_triples'] for r in csv.DictReader(f) if int(r['surviving_adjacent_tip_test'])}
    count=0
    baseline=set(expected);sizes=Counter();zips=Counter()
    with gzip.open(OUT/'parquet-c5-h82-outer-collars.jsonl.gz','rt') as f:
        for line in f:
            data=json.loads(line);sizes[check(data)]+=1
            expected.remove(data['shape']);zips[data['zips']]+=1;count+=1
    assert not expected and len(baseline)==count
    print(f'verified {count} distinct first-layer patterns, {min(sizes)}..{max(sizes)} faces per disk')
    print('witnesses by number of first-layer rim identifications',sorted(zips.items()))


if __name__=='__main__':
    main()
