"""Sound finite-extension planning from prescribed regular faces.

A plan is conditional on an injective admissible realization, not a realization
count. Every listed hinge/sphere keeps both signs, including coincident signs.
No generic rigidity, numerical rank, reflection quotient, or case ID is used.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import argparse
import json
from pathlib import Path
from time import monotonic

from flint import arb, ctx


def add(a, b): return (a[0]+b[0], a[1]+b[1])
def neg(a): return (-a[0], -a[1])
def sub(a, b): return add(a, neg(b))
def mul(a, b): return (a[0]*b[0]+5*a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def scale(a, n): return (a[0]*n, a[1]*n)


def positive(a):
    """Exact sign in Q(sqrt(5)), with no numerical approximation."""
    x, y = a
    if not y: return x > 0
    if not x: return y > 0
    if x > 0 and y > 0: return True
    if x < 0 and y < 0: return False
    return x*x > 5*y*y if x > 0 else 5*y*y > x*x


def chord(n, k):
    k = min(k, n-k)
    return (1, 1) if k == 1 else (n, k)


def exact_chord(key):
    return {(1,1):(Q(1),Q(0)), (4,2):(Q(2),Q(0)),
            (5,2):(Q(3,2),Q(1,2)), (6,2):(Q(3),Q(0)),
            (6,3):(Q(4),Q(0))}.get(key)


_CHORD_PREC = 128


@lru_cache(maxsize=512)
def _chord_ball(key):
    """Enclose a squared chord of a unit regular polygon at _CHORD_PREC."""
    if key == (1, 1):
        return arb(1)
    if not isinstance(key, tuple) or len(key) != 2:
        return None
    n, k = key
    if not (type(n) is int and type(k) is int and n >= 3 and 0 < k < n):
        return None
    with ctx.workprec(_CHORD_PREC):
        return ((arb(k)/n).sin_pi() / (arb(1)/n).sin_pi())**2


@lru_cache(None)
def strict_corner(sizes):
    angles = [Q(n-2, n) for n in sizes]
    return sum(angles) < 2 and 2*max(angles) < sum(angles)


@lru_cache(None)
def heron(keys):
    values = [exact_chord(k) for k in keys]
    if any(v is None for v in values):
        # Only a strictly positive lower bound proves noncollinearity.
        with ctx.workprec(_CHORD_PREC):
            bounds = list(map(_chord_ball, keys))
            if any(v is None for v in bounds): return False
            x, y, z = bounds
            return 4*x*y - (x+y-z)**2 > 0
    x, y, z = values
    d = sub(add(x, y), z)
    return positive(sub(scale(mul(x,y),4),mul(d,d)))


@lru_cache(None)
def five_distance(keys):
    values = [exact_chord(k) for k in keys]
    if any(v is None for v in values):
        with ctx.workprec(_CHORD_PREC):
            bounds = list(map(_chord_ball, keys))
            if any(v is None for v in bounds): return False
            u, v, a, b, c = bounds
            residual = u*(a+v-c)**2 - v*(u+a-b)**2
            # A ball meeting zero is inconclusive, including exact equality.
            return residual > 0 or residual < 0
    u, v, a, b, c = values
    d, e = sub(add(a,v),c), sub(add(u,a),b)
    return sub(mul(u,mul(d,d)),mul(v,mul(e,e))) != (0,0)


def prepare(faces):
    if not faces or any(len(f)<3 or len(f)!=len(set(f)) for f in faces):
        raise ValueError('Expected nonempty simple face cycles')
    vertices = sorted(set().union(*map(set,faces)))
    incident, neighbors, edges, metric = defaultdict(list), defaultdict(set), defaultdict(list), {}
    face_sets = list(map(set, faces))
    conflicts = []
    for i, f in enumerate(faces):
        for a in f: incident[a].append(i)
        for a,b in zip(f, f[1:]+f[:1]):
            neighbors[a].add(b); neighbors[b].add(a)
            edges[tuple(sorted((a,b)))].append(i)
        for a,b in combinations(range(len(f)),2):
            pair, key = tuple(sorted((f[a],f[b]))), chord(len(f),b-a)
            if pair in metric and metric[pair] != key:
                # Preserve disagreement for exact constraints; never erase a branch.
                conflicts.append(list(pair))
            else: metric[pair] = key
    eligible = set()
    if all(len(uses)==2 for uses in edges.values()):
        for v in vertices:
            if len(incident[v]) != 3 or len(neighbors[v]) != 3: continue
            # Require the three corners to form the neighbor triangle.
            links = [frozenset((f[(f.index(v)-1)%len(f)], f[(f.index(v)+1)%len(f)])) for f in (faces[i] for i in incident[v])]
            if len(set(links))==3 and strict_corner(tuple(sorted(len(faces[i]) for i in incident[v]))):
                eligible.add(v)
    groups, group = [], {}
    for v in sorted(eligible):
        if v in group: continue
        stack, members = [v], []
        group[v] = len(groups)
        while stack:
            w=stack.pop(); members.append(w)
            for u in sorted(neighbors[w]&eligible):
                if u not in group: group[u]=group[v]; stack.append(u)
        groups.append(sorted(members))
    hinges = []
    for edge, uses in sorted(edges.items()):
        ends = eligible.intersection(edge)
        if len(uses)==2 and ends:
            v=min(ends); a,b=uses
            hinges.extend([(a,b,edge,v,group[v]),(b,a,edge,v,group[v])])
    chords = {v:set() for v in vertices}
    for a,b in metric: chords[a].add(b); chords[b].add(a)
    return dict(vertices=vertices, face_sets=face_sets, metric=metric, chords=chords,
                hinges=hinges, islands=groups, conflicts=conflicts)


def sphere_certificate(v, anchors, faces, metric):
    def d(a,b): return metric.get(tuple(sorted((a,b))))
    for f in faces:
        common=sorted(set(anchors)&f)
        if len(common)>=3:
            return common[:3], dict(rule='regular_face', face_vertices=sorted(f))
    for abc in combinations(anchors,3):
        a,b,c=abc
        if d(v,a)==d(v,b)==d(v,c):
            return list(abc),dict(rule='equal_radii_injective')
        sides=(d(a,b),d(a,c),d(b,c))
        if None not in sides and heron(sides):
            return list(abc),dict(rule='positive_heron', squared_chords=sides)
        for x,y,z in ((a,b,c),(b,a,c),(c,a,b)):
            keys=(d(x,y),d(x,z),d(v,x),d(v,y),d(v,z))
            if None not in keys and five_distance(keys):
                return list(abc),dict(rule='five_distance_noncollinearity', order=[x,y,z], squared_chords=keys)
        # A short two-sector path y,p,z in the link of x. With unit
        # xy,xz,xp, collinearity and injectivity would force antipodes
        # and hence py^2+pz^2=4. The allowed chord pairs sum to less.
        # This is a pointwise proof, even when p has not yet been placed.
        # Every link path of length < pi uses either a single face or
        # two sectors of sizes (3,3), (3,4), or (3,5).
        unit = (1,1)
        for x,y,z in ((a,b,c),(b,a,c),(c,a,b)):
            if d(x,y) != unit or d(x,z) != unit:
                continue
            for p in sorted({w for f in faces if x in f for w in f} - set(abc)):
                if d(x,p) != unit:
                    continue
                chords = (d(p,y), d(p,z))
                if unit in chords and all(k in (unit, (4,2), (5,2)) for k in chords):
                    return list(abc),dict(rule='short_star', center=x, tips=[y,z],
                                          witness=p, squared_chords=chords)
    return None


def from_base(faces, base, data, initial_known=None):
    known=set(faces[base]) if initial_known is None else set(initial_known)
    steps=[]; binary=0
    all_vertices=set(data['vertices']); fs=data['face_sets']
    while known != all_vertices:
        active={i for i,f in enumerate(fs) if f<=known}
        free=[i for i,f in enumerate(fs) if i not in active and len(f&known)>=3]
        if free:
            child=min(free,key=lambda i:(-len(fs[i]-known),i))
            steps.append(dict(kind='panel',face=child,anchors=sorted(fs[child]&known)[:3],added=sorted(fs[child]-known)))
            known.update(fs[child]); continue
        choices=[h for h in data['hinges'] if h[0] in active and h[1] not in active]
        if choices:
            parent,child,edge,v,island=min(choices,key=lambda h:(-len(fs[h[1]]-known),h))
            steps.append(dict(kind='hinge',parent=parent,child=child,edge=list(edge),vertex=v,island=island,sign=binary,added=sorted(fs[child]-known)))
            binary+=1; known.update(fs[child]); continue
        options=[]
        for v in sorted(all_vertices-known):
            anchors=sorted(known&data['chords'][v])
            if len(anchors)<3: continue
            proof=sphere_certificate(v,anchors,fs,data['metric'])
            if proof is not None:
                gain=sum(len(f-known) for f in fs if v in f and len(f&known)>=2)
                options.append((-gain,-len(anchors),v,proof))
        if not options: break
        _,_,v,(anchors,proof)=min(options,key=lambda item:item[:3])
        steps.append(dict(kind='sphere',vertex=v,anchors=anchors,noncollinearity=proof,sign=binary))
        binary+=1; known.add(v)
    return dict(base_face=base, complete=len(known)==len(all_vertices), reached=sorted(known),
                unresolved_vertices=sorted(all_vertices-known), binary_steps=binary,
                extension_bound=2**binary if known==all_vertices else None, steps=steps)


def plan(faces):
    """Find a sufficient finite construction; failure means no conclusion."""
    start=monotonic(); data=prepare(faces); best=None; tried=0
    for base in sorted(range(len(faces)),key=lambda i:(-len(faces[i]),i)):
        trial=from_base(faces,base,data); tried+=1
        if best is None or (not trial['complete'],len(trial['unresolved_vertices']),trial['binary_steps']) < (not best['complete'],len(best['unresolved_vertices']),best['binary_steps']): best=trial
        if trial['complete']: break
    best.update(islands=data['islands'], chord_conflicts=data['conflicts'], bases_tried=tried,
                seconds=monotonic()-start, input_face_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                scope='conditional finite-extension schedule; both signs retained; no realization or admissibility conclusion')
    return best


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--catalogue',type=Path,required=True); parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    raw=(args.catalogue/'manifest.json').read_bytes(); manifest=json.loads(raw); start=monotonic(); unresolved=[]; counts=Counter(); total=0
    with (args.out/'structural-plans.jsonl').open('w') as out:
        for entry in manifest['entries']:
            blob=(args.catalogue/entry['input']).read_bytes()
            if sha256(blob).hexdigest()!=entry['input_sha256']: raise ValueError('Input identity changed')
            result=plan(json.loads(blob)['faces']); result.update(alias=entry['alias'],case=entry['case'],source_sha256=entry['input_sha256'])
            out.write(json.dumps(result,separators=(',',':'))+'\n'); total+=1
            if result['complete']: counts[result['binary_steps']]+=1
            else: unresolved.append(entry['alias'])
            if total%500==0: out.flush(); print(json.dumps(dict(processed=total,unresolved=len(unresolved),seconds=monotonic()-start)),flush=True)
    summary=dict(count=total,finite_extension_plans=total-len(unresolved),unresolved=unresolved,binary_step_histogram=dict(sorted(counts.items())),seconds=monotonic()-start,manifest_sha256=sha256(raw).hexdigest(),scope='Structural finite-extension coverage only; no realization enumeration or admissibility tests')
    (args.out/'structural-summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps({k:v for k,v in summary.items() if k!='unresolved'} | {'unresolved_count':len(unresolved)}),flush=True)

if __name__=='__main__': main()
