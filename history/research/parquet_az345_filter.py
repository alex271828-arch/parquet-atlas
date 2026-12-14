"""Fixed-metric BLS and Gram filters for the global AZ345 closed-map census.

Input JSONL rows contain id and faces, with each face [vertices, angle_labels].
Surviving rows carry exact lengths and squared distances. Integer triples p,q,d
encode (p+q*phi)/d, where phi=(1+sqrt(5))/2. Reflections are immaterial.
"""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
from math import lcm
from multiprocessing import Pool
from pathlib import Path
from tempfile import NamedTemporaryFile

from flint import fmpq
from parquet_c5_z_rigidity import edge_cycles, length_classes, equations
from parquet_small_z_3355_22_exact_lengths import PHI, T, coeff, rref, sign, verdict


def edge(a, b):
    return (a, b) if a < b else (b, a)


def encode(x):
    if isinstance(x, fmpq):
        return [int(x.p), 0, int(x.q)]
    a, b = coeff(x)
    d = lcm(int(a.denominator), int(b.denominator))
    return [int(b*d), int(a*d), d]


def value_sign(x):
    if isinstance(x, fmpq):
        return int(x > 0) - int(x < 0)
    return sign(x)


@lru_cache(maxsize=4096)
def choose_lengths(n, equations_key):
    """Return a verified vector of class lengths or a feasibility certificate."""
    zero, one = PHI.zero, PHI.one
    if not equations_key:
        return 'positive', (one,)*n, n
    rows = []
    for terms in equations_key:
        row = [zero]*n
        for j, a, b in terms:
            row[j] += a + b*T
        rows.append(row)
    matrix, pivots = rref(rows, n)
    free = sorted(set(range(n))-set(pivots))
    forms = [None]*n
    for i,j in enumerate(free):
        forms[j] = tuple(one if i==k else zero for k in range(len(free)))
    for j,row in zip(pivots, matrix.to_list()):
        forms[j] = tuple(-row[k] for k in free)
    for j,form in enumerate(forms):
        if all(sign(c)<=0 for c in form):
            return 'impossible', dict(nonpositive_class=j), len(free)
    d = [1]*len(free)
    values = [sum(form, zero) for form in forms]
    if any(sign(x)<=0 for x in values):
        # Every free variable is itself a positive edge class. Adding only the
        # nontrivial inequalities avoids burdening the LP with redundant rows.
        H = tuple(dict.fromkeys([forms[j] for j in free] +
                                 [f for f in forms if any(sign(x)<0 for x in f)]))
        status, result = verdict(H)
        if status != 'positive':
            return status, result, len(free)
        d = result
        values = [sum((c*t for c,t in zip(form,d)),zero) for form in forms]
    assert all(sign(v)>0 for v in values)
    assert all(sum((c*v for c,v in zip(row,values)),zero)==zero for row in rows)
    return 'positive', tuple(x/values[0] for x in values), len(free)


def fixed_metric(faces):
    ids, cycles = edge_cycles(faces)
    classes = length_classes(cycles, len(ids))
    rows, _ = equations(cycles, classes)
    status, result, dim = choose_lengths(max(classes)+1, tuple(map(tuple,rows)))
    if status != 'positive':
        return status, result, dim
    lengths = {e:result[classes[j]] for e,j in ids.items()}
    if all(len(v)!=5 for v,w in faces) and all(not coeff(t)[0] for t in lengths.values()):
        lengths = {e:fmpq(coeff(t)[1]) for e,t in lengths.items()}
    return status, lengths, dim


def chords_and_dependencies(faces, lengths):
    """Every non-edge chord on this alphabet skips just one corner."""
    one = next(iter(lengths.values()))**0
    twice_cosine = {3:one, 4:0*one, 5:-T, 6:-one}
    chords = {e:x*x for e,x in lengths.items()}
    for v,w in faces:
        for i,b in enumerate(v):
            a,c = v[i-1],v[(i+1)%len(v)]
            u,t = lengths[edge(a,b)],lengths[edge(b,c)]
            s = u*u+t*t-twice_cosine[w[i]]*u*t
            assert chords.setdefault(edge(a,c),s) == s
    relations = []
    for v,w in faces:
        a,b,c = v[:3]
        U,V = chords[edge(a,b)],chords[edge(a,c)]
        W = (U+V-chords[edge(b,c)])/2
        det = U*V-W*W
        assert value_sign(det)>0
        for x in v[3:]:
            X = chords[edge(a,x)]
            B = (U+X-chords[edge(b,x)])/2
            C = (V+X-chords[edge(c,x)])/2
            bweight,cweight = (V*B-W*C)/det,(U*C-W*B)/det
            weights = {a:one-bweight-cweight,b:bweight,c:cweight,x:-one}
            # sum weights_i * distance(y,i)^2 is independent of y.
            # In general this constant is nonzero.
            constant = bweight*U+cweight*V-X
            relations.append((weights,constant))
    return chords, relations


def add(row, key, value):
    if value:
        v = row.get(key,0)+value
        if v:
            row[key]=v
        else:
            row.pop(key,None)


def forced_distances(vertices, chords, relations):
    """Eliminate the linear face relations in the global distance matrix."""
    pivots = {}
    for weights,rhs in relations:
        for y in vertices:
            value = rhs
            row = {}
            for i,c in weights.items():
                if i==y:continue
                key=edge(y,i)
                if key in chords:
                    value -= c*chords[key]
                else:
                    add(row,key,c)
            while row:
                k = min(row)
                a = row.pop(k)
                if k not in pivots:
                    pivots[k]=({j:c/a for j,c in row.items()},value/a)
                    break
                terms,r=pivots[k]
                value -= a*r
                for j,c in terms.items():add(row,j,-a*c)
            else:
                if value:return None
    forced = dict(chords)
    solved = {}
    for k in sorted(pivots,reverse=True):
        terms,rhs = pivots[k]
        free = {}
        for j,c in terms.items():
            if j not in solved:
                add(free,j,-c)
            else:
                other,value = solved[j]
                rhs -= c*value
                for h,b in other.items():add(free,h,-c*b)
        solved[k]=(free,rhs)
        if not free:forced[k]=rhs
    return forced


def support_gram(faces, vertices, dist):
    """Check PSD, rank three and strict side of each known facet.

    Relative to an anchor triangle, the residual point coordinates are signed
    heights on its normal line. Their Gram matrix is rank at most one, and
    all off-facet heights have the same nonzero sign in a convex polyhedron
    whose listed faces are maximal.
    """
    for (a,b),d in dist.items():
        if value_sign(d)<=0:return dict(reason='coincident or negative-distance vertices',vertices=[a,b])
    for f,(v,w) in enumerate(faces):
        a,b,c = v[:3]
        U,V = dist[edge(a,b)],dist[edge(a,c)]
        W = (U+V-dist[edge(b,c)])/2
        det = U*V-W*W
        projected = {}
        for x in vertices-set(v):
            keys = [edge(o,x) for o in (a,b,c)]
            if any(k not in dist for k in keys):continue
            X,Xb,Xc = [dist[k] for k in keys]
            B,C = (U+X-Xb)/2,(V+X-Xc)/2
            s,t = V*B-W*C,U*C-W*B
            height = det*X-s*B-t*C
            if value_sign(height)<=0:
                return dict(reason='nonpositive off-facet squared height',face=f,vertices=[x],value=encode(height))
            projected[x]=(X,B,C,s,t,height)
        for x,y in combinations(sorted(projected),2):
            if edge(x,y) not in dist:continue
            X,B,C,s,t,hx=projected[x]
            Y,D,E,_,_,hy=projected[y]
            prod=det*(X+Y-dist[edge(x,y)])/2-s*D-t*E
            if prod*prod!=hx*hy or value_sign(prod)<=0:
                return dict(reason='incompatible normal components',face=f,vertices=[x,y],
                            residual=encode(prod*prod-hx*hy),product=encode(prod))
    return None


def records(dist):
    return [[a,b,*encode(v)] for (a,b),v in sorted(dist.items())]


def filter_map(r):
    faces=[(tuple(v),tuple(w)) for v,w in r['faces']]
    for v,w in faces:
        if (len(v)!=len(w) or not (w in ((3,)*3,(4,)*4,(5,)*5) or
                (len(w)==4 and sorted(w)==[3,3,6,6]))):
            raise ValueError(f"unknown AZ345 angle word {w}")
    status,lengths,dim=fixed_metric(faces)
    out=dict(id=r['id'],length_dimension=dim)
    if status!='positive':
        return out|dict(status='reject_length' if status=='impossible' else 'length_undecided',reason=lengths)
    chords,rels=chords_and_dependencies(faces,lengths)
    vertices={x for v,w in faces for x in v}
    forced=forced_distances(vertices,chords,rels)
    reason=(dict(reason='inconsistent affine distances') if forced is None
            else support_gram(faces,vertices,forced))
    if reason:
        return out|dict(status='reject_gram',certificate=reason,lengths=records(lengths))
    return out|dict(status='advance',faces=r['faces'],metric=dict(field='phi',lengths=records(lengths),
                    squared_chords=records(chords),forced_squared_distances=records(forced)))


def read_stream(path):
    return gzip.open(path,'rt') if path.suffix=='.gz' else path.open()


def process(path, dest, pool):
    name=path.name.removesuffix('.gz').removesuffix('.jsonl')
    output=dest/(name+'.filtered.jsonl.gz')
    stats=Counter()
    with read_stream(path) as source, NamedTemporaryFile(dir=dest,prefix=name+'.',delete=False) as temp:
        tmp=Path(temp.name)
        try:
            with gzip.open(temp,'wt') as stream:
                inputs=map(json.loads,source)
                rows=pool.imap(filter_map,inputs,chunksize=32) if pool else map(filter_map,inputs)
                for row in rows:
                    stats[row['status']]+=1
                    stream.write(json.dumps(row,separators=(',',':'))+'\n')
            temp.flush()
            tmp.replace(output)
        finally:
            tmp.unlink(missing_ok=True)
    return output,stats


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw',nargs='+',type=Path)
    parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'output/parquet-az345/filters')
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    if args.workers<1:parser.error('--workers must be positive')
    args.output.mkdir(parents=True,exist_ok=True)
    pool=Pool(args.workers,maxtasksperchild=128) if args.workers>1 else None
    try:
        for path in args.raw:
            out,stats=process(path,args.output,pool)
            print(out,dict(stats),flush=True)
    finally:
        if pool:pool.close();pool.join()


if __name__=='__main__':
    main()
