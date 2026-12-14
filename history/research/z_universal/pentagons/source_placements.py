"""Candidate pyramid bases for the four sources, up to reflection.

Only the source maps enter. Point contacts are allowed. The placements
still need convexity and inverse contraction tests.
"""
from collections import Counter
from itertools import combinations
from identify import canonical, model


def action(faces, pentagons):
    # A directed edge and a surface orientation determine an automorphism.
    forward, reverse = {}, {}
    for face, _ in faces:
        for i, x in enumerate(face):
            a, b = face[i-1], face[(i+1) % len(face)]
            forward[x, a] = b
            reverse[x, b] = a
    start = next(iter(forward))
    for table in (forward, reverse):
        for dest in table:
            perm = dict(zip(start, dest))
            seen = set()
            stack = [start]
            while stack:
                x, y = stack.pop()
                if (x,y) in seen:
                    continue
                seen.add((x,y))
                a = forward[x,y]
                b = table[perm[x],perm[y]]
                if perm.setdefault(a,b) != b:
                    break
                stack.extend([(x,a),(y,x)])
            else:
                if len(set(perm.values())) == len(perm):
                    assert len(seen)==len(forward)
                    yield tuple(pentagons.index({perm[x] for x in f}) for f in pentagons)


def count(faces):
    P = [set(f) for f,_ in faces if len(f)==5]
    g = list(action(faces,P))
    assert len(g)==canonical(faces)[1]
    # Every corner of a cut base meets another pentagon on the source.
    deg = Counter(x for f in P for x in f)
    sites = [i for i,f in enumerate(P) if all(deg[x]>=2 for x in f)]
    marked, reps = Counter(), []
    recovered = Counter()
    for u in range(len(sites)+1):
        for L in combinations(sites,u):
            if any(len(P[i]&P[j])>1 for i,j in combinations(L,2)):
                continue
            marked[u] += 1
            orbit = {tuple(sorted(pi[i] for i in L)) for pi in g}
            if L == min(orbit):
                reps.append(L)
                recovered[u] += len(orbit)
    assert recovered == marked
    return len(g),sum(marked.values()),reps


if __name__=='__main__':
    # The equality p+u=12 excludes p=0 because a Z has obtuse corners.
    total=Counter()
    for name,src in [('Dodecahedron',model(False,1)),('Icosidodecahedron',model(True,0)),('J34',model(True,1)),('J48',model(True,0,True))]:
        order,n,orbits=count(src)
        distrib=Counter(len(x) for x in orbits)
        print(name, 'group',order,'placements',n,'orbits',len(orbits),dict(distrib))
        total.update(distrib)
    print('All sources before excluding p=0',sum(total.values()),dict(sorted(total.items())))
    print('Candidates with p>=1', sum(total.values())-total[12])
    print('By pentagon count', {12-u: total[u] for u in range(12)})

