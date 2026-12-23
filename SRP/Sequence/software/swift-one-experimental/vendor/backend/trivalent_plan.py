"""Compile a finite signed construction from trivalent hinges and prescribed face chords."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json


MAX_INDEPENDENT_SIGNS = 12  # A planning limit; exceeding it cannot establish absence.


@lru_cache(None)
def strict_corner(sizes):
    """The three spherical side lengths are the panel angles, in units of pi."""
    angles = [Fraction(n-2, n) for n in sizes]
    return sum(angles) < 2 and 2*max(angles) < sum(angles)


def hinge_data(faces):
    incident = defaultdict(list)
    neighbors = defaultdict(set)
    edges = defaultdict(list)
    for i, face in enumerate(faces):
        for j, a in enumerate(face):
            b = face[(j+1) % len(face)]
            edges[tuple(sorted((a,b)))].append(i)
            incident[a].append(i)
            neighbors[a].add(b)
            neighbors[b].add(a)
    if any(len(uses)!=2 for uses in edges.values()):
        return None
    eligible = {v for v, corners in incident.items() if len(corners)==len(neighbors[v])==3
                and strict_corner(tuple(sorted(len(faces[i]) for i in corners)))}

    components, group = [], {}
    for v in sorted(eligible):
        if v in group: continue
        stack = [v]
        group[v] = len(components)
        members = []
        while stack:
            w = stack.pop()
            members.append(w)
            for k in neighbors[w] & eligible:
                if k not in group:
                    group[k] = group[v]
                    stack.append(k)
        components.append(sorted(members))
    hinges = defaultdict(list)
    for e, (p,c) in edges.items():
        ends = sorted(eligible.intersection(e))
        if ends:
            v = ends[0]  # If both ends qualify their component signs agree.
            hinges[c].append((p,e,v,group[v]))
            hinges[p].append((c,e,v,group[v]))
    return incident, components, hinges


def schedule(faces, base, incident, members, hinges, chords, seed=None):
    active = {base} if seed is None else {base,seed['other_face']}
    known = set().union(*(faces[i] for i in active))
    steps = []
    components = []
    spheres = 0
    while len(known)<len(incident):
        # Any full panel can serve as a parent; the metric solver tests all its chords.
        active.update(i for i, face in enumerate(faces) if set(face)<=known)
        free = [i for i, face in enumerate(faces) if i not in active and len(known.intersection(face))>=3]
        if free:
            child = min(free,key=lambda i:(-len(set(faces[i])-known),i))
            anchors = [v for v in faces[child] if v in known][:3]
            steps.append(dict(kind='panel',child=child,anchors=anchors))
        else:
            choices = [(group not in components,-len(set(faces[c])-known),c,p,e,v,group)
                       for c in hinges if c not in active for p,e,v,group in hinges[c] if p in active]
            if choices:
                _,_,child,parent,edge,v,group = min(choices)
                if group not in components: components.append(group)
                steps.append(dict(kind='hinge',parent=parent,child=child,edge=list(edge),
                                  vertex=v,component=components.index(group)))
            else:
                fixed = {v:sorted(known & chords[v]) for v in incident if v not in known}
                possible = [v for v in fixed if len(fixed[v])>=3]
                if not possible: return None
                v = min(possible,key=lambda v:(-sum(len(known.intersection(faces[i]))>=2 for i in incident[v]),
                                               -len(fixed[v]),v))
                steps.append(dict(kind='sphere',vertex=v,anchors=fixed[v],sign_index=spheres))
                spheres += 1
                known.add(v)
                if len(components) + spheres - (seed is None and bool(components))>MAX_INDEPENDENT_SIGNS: return None
                continue
        known.update(faces[child])
        active.add(child)
        if len(components) + spheres - (seed is None and bool(components))>MAX_INDEPENDENT_SIGNS: return None
    if seed is None and not components: return None
    for step in steps:
        if step['kind']=='sphere':
            step['sign_index'] += len(components)
    signs = len(components) + spheres
    chart=dict(base_face=base,steps=steps,components=[members[k] for k in components],
               sphere_count=spheres,sign_count=signs,word_count=1 << (signs-int(seed is None)))
    if seed is not None:chart['seed']=seed
    return chart


def plan(faces):
    """Try a labeled base face, exhaustible up to one simultaneous global reflection."""
    data = hinge_data(faces)
    if data is None: return None
    incident, members, hinges = data
    chords = {v:set().union(*(faces[i] for i in corners))-{v} for v,corners in incident.items()}
    best = None

    if members:
        for base in sorted(range(len(faces)),key=lambda i:(-len(faces[i]),i)):
            trial = schedule(faces,base,incident,members,hinges,chords)
            if trial is not None and (best is None or trial['word_count']<best['word_count']):
                best = trial
                if best['word_count']==1: break
    if best is None:
        lengths = Counter(map(len,faces))
        if not (lengths[3] or lengths[4]) or not any(c>=2 for c in lengths.values()):
            return None
        from docked_rims import seeds
        for seed in seeds(faces):
            trial=schedule(faces,seed['base_face'],incident,members,hinges,chords,seed)
            if trial is not None and (best is None or trial['word_count']<best['word_count']):
                best=trial
                if best['word_count']==1: break
    if best is not None:
        best['faces_sha256'] = sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    return best
