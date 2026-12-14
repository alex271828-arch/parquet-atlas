"""Recognize the paired rotunda balance blocks and count their orbits.

The default run needs only Python 3.10+ and the three small project files
parquet_rotunda_{burnside.py,fixed_sums.py,cuts.json}. With --metric also
check the linear equivalence over Q(sqrt(5)) against the exact face equations
in parquet_rotunda_cuts.py (project python3.10, FLINT). Use --show to inspect
the integer column assigned to every constrained symbol.
"""
from collections import Counter
from itertools import product
import argparse
import json

from parquet_rotunda_burnside import CUTS, KINDS, LABELS, bases, contacts
from parquet_rotunda_fixed_sums import coefficients, evaluate, fixed_poly


def pair(row):
    """Sign partition modulo global reversal."""
    return tuple(sorted(''.join(sorted(i for i, x in row.items() if sign*x > 0))
                        for sign in (1, -1)))


def blocks(pairs):
    """Components of the bipartite symbol/cocircuit support graph."""
    left = [{c: (1 if c in p else -1) for c in p+n} for p, n in pairs]
    while left:
        block = [left.pop()]
        for row in block:
            for other in list(left):
                if row.keys() & other.keys():
                    block.append(other)
                    left.remove(other)
        yield block


def graphic(block):
    """Recover an incidence matrix from the single-vertex cuts."""
    n = (len(block)+1).bit_length()
    assert 2 <= n <= 5 and 2**(n-1)-1 == len(block)
    letters = sorted(set().union(*block))
    # Unsigned parallelism is equality of the row-vanishing patterns.
    lines = {c:tuple(c in row for row in block) for c in letters}
    assert len(set(lines.values())) == n*(n-1)//2
    stars = [row for row in block if len({lines[c] for c in row}) == n-1]
    if n == 2:
        stars = stars * 2
    assert len(stars) == n
    for signs in product((1, -1), repeat=n-1):
        cols = {c:tuple(e*r.get(c, 0) for e, r in zip((1,)+signs, stars))
                for c in letters}
        if all(v.count(1) == v.count(-1) == 1 for v in cols.values()):
            break
    else:
        raise AssertionError('Cannot orient the cuts')
    assert len({tuple(i for i,x in enumerate(v) if x) for v in cols.values()}) == n*(n-1)//2
    regen = {pair({c:sum(v[i] for i in range(n-1) if mask >> i & 1)
                   for c, v in cols.items()}) for mask in range(1, 2**(n-1))}
    return f'A{n-1}', {c:v[:-1] for c,v in cols.items()}, regen


def pentagonal(block):
    """Sort five lines in a half-turn. Use (1,j) for the rational model."""
    letters = sorted(set().union(*block))
    zeros = [sorted(set(letters)-r.keys()) for r in block]
    assert all(zeros) and sorted(sum(zeros, [])) == letters
    a = zeros[0][0]
    signs = {a:1, **block[0]}
    other = next(r for r in block if a in r)
    for b in zeros[0]:
        signs[b] = other[b]*other[a]
    cols = {b:(signs[b], 0) for b in zeros[0]}
    for r, line in zip(block[1:], zeros[1:]):
        # Turn row so it evaluates negatively on the initial ray.
        preceding = sum(r[z[0]]*signs[z[0]]*r[a] > 0 for z in zeros if z[0] in r)
        for b in line:
            cols[b] = (signs[b], signs[b]*preceding)
    assert {y*x for x,y in cols.values()} == set(range(5))
    # Each pentagonal block contains a regular pentagon of contact vectors
    # in the original angular model: choose every other ray of the decagon.
    oriented = {(x*y + (5 if x < 0 else 0)) % 10
                for letter,(x,y) in cols.items() if not letter.isdigit()}
    assert any(set(range(k,10,2)) <= oriented for k in (0,1))
    regen = {pair({c:y-j*x for c,(x,y) in cols.items()}) for j in range(5)}
    return 'H2', cols, regen


def recognize(pairs):
    result = []
    for rows in blocks(pairs):
        name, cols, regen = (pentagonal if len(rows) == 5 else graphic)(rows)
        assert regen == {pair(r) for r in rows} and len(regen) == len(rows)
        result.append((name, cols, sorted(regen)))
    return sorted(result, key=lambda b:(b[0], sorted(b[1])))


def rref(rows):
    """Nonzero rows of reduced echelon form, indexed by leading columns."""
    from parquet_rotunda_cuts import REAL, echelon
    piv = echelon([{j:x for j,x in enumerate(row) if x != 0} for row in rows])
    out = {}
    for j in sorted(piv, reverse=True):
        row = [piv[j].get(k, REAL(int(k==j))) for k in range(len(rows[0]))]
        for k, old in out.items():
            if row[k] != 0:
                row = [a-row[k]*b for a,b in zip(row, old)]
        out[j] = row
    return out


def exact_check(kind, R, parts):
    """Check ker(D) = diag(w)^(-1) ker(model), with every w strictly positive."""
    from parquet_rotunda_cuts import REAL, system, echelon, certify_base
    n, labels, rows = system(kind, R)
    certify_base(n, rows)
    p = echelon(rows)
    D = [[p[i].get(j, REAL(int(i==j))) for j in range(n,n+len(labels))]
         for i in p if i >= n]
    phi = (REAL(1)+REAL(5).sqrt())/2
    # Unit H2 directions spaced by pi/5, in the first two directions as basis.
    rays = [(1,0),(0,1),(-1,phi),(-phi,phi),(-phi,1)]
    U = []
    for name, cols, _ in parts:
        for k in range(int(name[1])):
            def entry(c):
                if c not in cols:
                    return REAL(0)
                v = cols[c]
                if name == 'H2':
                    x,y = v
                    return REAL(x)*rays[x*y][k]
                return REAL(v[k])
            U.append([entry(LABELS[j]) for j in labels])
    A, B = rref(D), rref(U)
    assert A.keys() == B.keys() and len(A) == len(U)
    if kind == 'seam' and not R:
        # The intact partial seam requires no rescaling, even on shift legs.
        arrows = []
        for symbol in labels:
            t, i = divmod(symbol, 5)
            arc_kind = t % 2 if t < 4 else 2
            start, end = [(i-1, i-2), (i-2, i), (i, i+2)][arc_kind]
            if t in (2,3,5):
                start, end = end, start
            arrows.append((start%5, end%5))
        flow = [[REAL(int(v==j)-int(u==j)) for u,v in arrows] for j in range(5)]
        assert A == rref(flow)
    if kind == 'seam' and R == {30,31}:
        # Complex balance over the real basis 1,zeta for zeta=exp(2pi i/5).
        powers = [(REAL(1), REAL(0))]
        for _ in range(4):
            u,v = powers[-1]
            powers.append((-v,u+(phi-1)*v))
        columns = []
        for symbol in labels:
            t,i = divmod(symbol,5)
            scale = {1:REAL(1),3:REAL(-1),4:-1/phi,5:1/phi}[t]
            columns.append([scale*x for x in powers[(3*i+int(t>=4))%5]])
        assert A == rref(list(zip(*columns)))
    # A_ij = B_ij w_j / w_i on a common echelon chart.
    adj = [[] for j in labels]
    for i in A:
        for j,(x,y) in enumerate(zip(A[i],B[i])):
            assert (x == 0) == (y == 0)
            if y != 0:
                adj[i].append((j,x/y))
                adj[j].append((i,y/x))
    w = {}
    for i in range(len(labels)):
        if i in w:
            continue
        w[i] = REAL(1)
        queue = [i]
        for u in queue:
            for v,ratio in adj[u]:
                if v not in w:
                    w[v] = ratio*w[u]
                    queue.append(v)
                assert w[v] == ratio*w[u] and REAL.gt(w[v],0)
    return n-sum(j<n for j in p)


def check_templates():
    """Compare the edge lines to the theoretical list in the eight maximal fans."""
    from parquet_rotunda_fans import joins, cross, polar, REAL, PHI, POLE

    x = 2*polar(2,0)[0]
    a,b,c = 1/x, PHI/x, ((1+x)/(2+x)).sqrt()
    def cap(offset):
        return ([polar(offset+2+4*j,0) for j in range(5)] +
                [polar(offset+4+8*j,a,b) for j in range(5)] +
                [polar(offset+8*j,b,a) for j in range(5)])
    upper, like, twisted = cap(0), cap(4), cap(-2)
    legs = [polar(1+2*j,c,(1-c*c).sqrt()) for j in range(20)]
    expected = {'seam':upper+like, 'rectangles0':upper+like+[POLE],
                'rectangles1':upper+[POLE],
                'trapezoids1':upper+[polar(4+8*j,b,a) for j in range(5)],
                'antiprism':upper+twisted+legs}
    lines = []
    def line(v):
        t = next(w for w in v if w!=0)
        w = tuple(z/t for z in v)
        for i,u in enumerate(lines):
            if w == u:
                return i
        lines.append(w)
        return len(lines)-1
    wanted = {k:{line(v) for v in vecs} for k,vecs in expected.items()}
    assert len(lines)==61 and [len(wanted[k]) for k in KINDS]==[25,26,16,20,50]
    count = 0
    for kind,shifts,faces,normals in joins():
        if kind=='seam' and len(shifts)<5:
            continue
        adjacent, split = {}, {}
        for i,(ring,word) in enumerate(faces):
            for u,v,k in zip(ring,ring[1:]+ring[:1],word):
                adjacent.setdefault(tuple(sorted((u,v))),[]).append(i)
                if u>=100 and k==3:
                    split.setdefault(u,[]).append(i)
        pairs = list(adjacent.values())+list(split.values())
        vertices = len(set().union(*(ring for ring, _ in faces))) + len(split)
        assert vertices==60 and len(split)==20 and vertices-len(pairs)+len(faces)==2
        actual = {line(cross(normals[i],normals[j])) for i,j in pairs}
        assert actual==wanted[kind]
        count += 1
    assert count==8
    print('Eight 60-vertex templates verified. Edge-line union:',len(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metric', action='store_true')
    parser.add_argument('--show', action='store_true')
    args = parser.parse_args()
    data = json.loads(CUTS.read_text())
    totals, counts, family, basesizes = Counter(), Counter(), Counter(), Counter()
    records = {}
    for kind in KINDS:
        for key,R,H in bases(kind):
            parts = recognize(data[key])
            name = '+'.join(t for t,_,_ in parts) or 'free'
            pairs = [row for _,_,rows in parts for row in rows]
            active = {LABELS[e] for e in contacts(R)}
            if kind == 'seam':
                for i in range(5):
                    if 20+i not in R and 25+i not in R:
                        active.update([str(i),str(i+5)])
                        for _,cols,_ in parts:
                            a, b = cols.get(str(i),()),cols.get(str(i+5),())
                            assert a == tuple(-t for t in b)
            assert all(set(cols) <= active for _,cols,_ in parts)
            cuts = coefficients(pairs)
            v, rem = divmod(sum(evaluate(fixed_poly(kind,R,g,cuts)) for g in H),len(H))
            assert not rem
            totals[name] += v
            family[kind] += v
            counts[name] += 1
            records[key] = v
            if args.metric:
                basesizes[exact_check(kind, R, parts)] += 1
            if args.show:
                print(key, v, name, [(n,dict(sorted(c.items()))) for n,c,_ in parts])
    assert set(records) == set(data) and len(records) == 95
    for name in sorted(counts):
        print(f'{name:8s} {counts[name]:3} bases  {totals[name]:11,} types')
    print('All:',sum(totals.values()), 'With pentagon balance:', sum(v for k,v in totals.items() if 'H2' in k))
    print('Two largest bases:',records['00000/00'],records['0000+/00'])
    print('By join:', dict(family))
    if args.metric:
        print('Verified exact positive column scalings for all 95 bases.')
        print('Dimension of the permanent length kernel:', dict(sorted(basesizes.items())))
        check_templates()
    assert sum(totals.values()) == 17463561


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable the verification assertions.')
    main()
