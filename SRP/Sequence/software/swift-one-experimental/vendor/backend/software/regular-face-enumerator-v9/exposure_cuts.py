"""Small necessary exposure inequalities selected from an anchor and two triangles.

Sampling chooses which five-point tests to add. Each test itself holds for every
strictly exposed realization, including realizations outside the sampled chart.
"""
from itertools import combinations
import math

import numpy as np


def _anchor_hinges(faces):
    gauge = max(range(len(faces)), key=lambda i: len(faces[i]))
    anchor = faces[gauge]
    base = set(anchor)
    hinges = []
    for edge, (a, b) in enumerate(zip(anchor, anchor[1:]+anchor[:1])):
        for face in faces:
            if len(face) == 3 and a in face and b in face:
                outside = set(face)-base
                if len(outside) == 1:
                    hinges.append((edge, outside.pop(), a, b))
    pairs = [(left, right) for left, right in combinations(hinges, 2)
             if left[1] != right[1] and left[0] != right[0]]
    if not pairs:
        return gauge, anchor, ()
    size = len(anchor)

    def priority(pair):
        i,j = pair[0][0], pair[1][0]
        gap = j-i
        return min(gap,size-gap), -abs(gap-(size+1)//2), -i, -j

    return gauge, anchor, max(pairs, key=priority)


def _sample_coordinates(anchor, hinges, resolution):
    """Sample two independent rotations for scheduling only."""
    size = len(anchor)
    turns = np.arange(size)*2*np.pi/size
    xy = np.zeros((size,3))
    xy[1:,:2] = np.cumsum(np.column_stack((np.cos(turns),np.sin(turns)))[:-1],axis=0)
    index = {v:i for i,v in enumerate(anchor)}
    retained = {a for _,_,a,_ in hinges} | {b for _,_,_,b in hinges}
    while len(retained) < min(5,size):
        def separation(v):
            return min(min(abs(index[v]-index[w]),size-abs(index[v]-index[w])) for w in retained)
        retained.add(max((v for v in anchor if v not in retained),key=separation))
    count = resolution**2
    angles = 2*np.pi*((np.arange(resolution)+.5)/resolution-.5)
    angle_grids = np.meshgrid(angles,angles,indexing='ij')
    coordinates = {v: np.broadcast_to(xy[index[v]],(count,3)) for v in anchor if v in retained}
    center = xy.mean(axis=0)
    for (_,v,a,b), phase in zip(hinges,angle_grids):
        mid = (xy[index[a]]+xy[index[b]])/2
        outward = mid-center
        outward /= np.linalg.norm(outward)
        angle = phase.ravel()
        position = mid+(math.sqrt(3)/2)*np.cos(angle)[:,None]*outward
        position[:,2] += math.sqrt(3)/2*np.sin(angle)
        coordinates[v] = position
    return coordinates


def select_circuits(faces, resolution=32, max_cuts=8):
    """Greedily cover sampled strict-interior events with a short exact cut list."""
    if resolution < 1 or max_cuts < 0:
        raise ValueError('Resolution must be positive and cut budget nonnegative')
    gauge, anchor, hinges = _anchor_hinges(faces)
    result = dict(gauge_index=gauge, anchor=anchor,
                  hinges=[dict(vertex=v,edge=[a,b]) for _,v,a,b in hinges],
                  sample_count=0, available_cuts=0, violating_samples=0, covered_samples=0,
                  circuits=[])
    if not hinges or not max_cuts:
        return result
    coordinates = _sample_coordinates(anchor,hinges,resolution)
    labels = list(coordinates)
    threshold = 1e-10*max(1.,len(anchor)/5)**3
    masks = {}
    for v in labels:
        others = [w for w in labels if w != v]
        for support in combinations(others,4):
            rays = [coordinates[w]-coordinates[v] for w in support]
            cofactors = []
            for i in range(4):
                a,b,c = rays[:i]+rays[i+1:]
                cofactors.append((-1)**i*np.einsum('ij,ij->i',a,np.cross(b,c)))
            witness = np.all(np.array(cofactors)>threshold,axis=0) | np.all(np.array(cofactors)<-threshold,axis=0)
            mask = int.from_bytes(np.packbits(witness).tobytes(),'big')
            if mask:
                masks[v,support] = mask
    all_events = 0
    for mask in masks.values(): all_events |= mask
    covered = 0
    chosen = []
    while len(chosen)<max_cuts and covered != all_events:
        candidate = max(masks, key=lambda row:(masks[row]&~covered).bit_count())
        chosen.append(candidate)
        covered |= masks[candidate]
    # Remove greedily chosen inequalities made redundant in the sample by later ones.
    for candidate in reversed(chosen[:]):
        others = 0
        for row in chosen:
            if row != candidate: others |= masks[row]
        if others == covered: chosen.remove(candidate)
    covered = 0
    for row in chosen:
        v,support = row
        gain = (masks[row]&~covered).bit_count()
        result['circuits'].append(dict(vertex=v,support=list(support),
                                       sampled_violations=masks[row].bit_count(),new_samples=gain))
        covered |= masks[row]
    result.update(sample_count=resolution**2, examined_labels=labels, available_cuts=len(masks),
                  violating_samples=all_events.bit_count(), covered_samples=covered.bit_count())
    return result


def circuit_inequalities(points, plan, z3):
    """Return QF_NRA conditions for arbitrary exact three-dimensional coordinates.

    For four rays from the tested vertex, the alternating 3x3 minors form a
    kernel vector. Four strictly positive or four strictly negative entries
    put the vertex inside the tetrahedron of the four support labels.
    """
    def determinant(a,b,c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1])
                +a[1]*(b[2]*c[0]-b[0]*c[2])
                +a[2]*(b[0]*c[1]-b[1]*c[0]))
    conditions = []
    for item in plan['circuits']:
        vertex = points[item['vertex']]
        rays = [tuple(x-y for x,y in zip(points[w],vertex)) for w in item['support']]
        cofactors = [z3.simplify((-1)**i*determinant(*(rays[:i]+rays[i+1:]))) for i in range(4)]
        conditions.extend([z3.Or(*(q <= 0 for q in cofactors)),
                           z3.Or(*(q >= 0 for q in cofactors))])
    return conditions
