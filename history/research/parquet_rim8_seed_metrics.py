"""Check the three extremal seed metrics on a fixed n=8 closed normal fan."""
from collections import defaultdict
from math import sqrt

import numpy as np
from flint import fmpq_mat
from scipy.optimize import linprog

from parquet_f_cap_witnesses import add, dot, scale, sub
from parquet_mixed_chains import REAL
from parquet_rim8_frames import neg
from parquet_rim8_lengths import directions


def limit_lengths(integer, radical, columns, target):
    """Find a nonnegative solution in Q(sqrt(2)) with the five prescribed sides."""
    rows, n = integer.shape
    prescribed = np.zeros((5, n), dtype=int)
    for i,j in enumerate(columns):
        prescribed[i,j] = 1
    a = np.vstack((integer, prescribed))
    b = np.vstack((radical, np.zeros_like(prescribed)))
    rhs = np.array([0]*rows + list(target), dtype=int)
    proposal = linprog(np.ones(n), A_eq=a+sqrt(2)*b, b_eq=rhs, bounds=(0,None), method="highs")
    if not proposal.success:
        return None
    selected, = np.where(proposal.x > 1e-8)
    u,v = a[:,selected], b[:,selected]
    # The positive columns of a basic feasible solution are independent.
    # Solve exactly on these columns, including equations for both components.
    mat = np.block([[u,2*v],[v,u]])
    right = np.concatenate((rhs,np.zeros_like(rhs)))
    augmented = fmpq_mat(np.column_stack((mat,right)).tolist())
    reduced,rank = augmented.rref()
    k = len(selected)
    if rank != 2*k or any(reduced[i,i] != 1 for i in range(2*k)):
        raise ValueError("Could not certify the proposed support of the limiting lengths")
    solution = fmpq_mat(2*k,1,[reduced[i,2*k] for i in range(2*k)])
    assert fmpq_mat(mat.tolist()) * solution == fmpq_mat(len(right),1,right.tolist())
    pairs = [(0,0)]*n
    for i,j in enumerate(selected):
        pairs[j] = solution[i,0], solution[k+i,0]
    root_two = REAL(2).sqrt()
    lengths = [REAL(x)+REAL(y)*root_two for x,y in pairs]
    assert all(not REAL.lt(t,0) for t in lengths)
    assert tuple(lengths[j] for j in columns) == target
    return lengths


def seed_metric_limits(facets):
    """Certify all B markings on a realized map; return the tested face indices.

    Each solution is normalized to unit restored-triangle side. Convex
    combinations with any strictly supported interior solution give every
    interior seed metric. The three degenerate maps only require weak support.
    """
    edges = {}
    neighbors = defaultdict(list)
    names = []
    for ring,w,_,dirs in facets:
        ids = []
        for i,(v,q) in enumerate(zip(ring,ring[1:]+ring[:1])):
            key = tuple(sorted((v,q)))
            if key not in edges:
                j = len(edges)
                edges[key] = j
                neighbors[v].append((q,j,dirs[i]))
                neighbors[q].append((v,j,neg(dirs[i])))
            ids.append(edges[key])
        names.append(ids)
    matrix = np.zeros((2*len(facets), len(edges), 2), dtype=int)
    for i,((_,w,_,_),ids) in enumerate(zip(facets,names)):
        for j,(a,b,c,d) in zip(ids,directions(w),strict=True):
            matrix[2*i,j] += (a,b)
            matrix[2*i+1,j] += (c,d)
    marked = []
    for i,(ring,word,_,_) in enumerate(facets):
        if sorted(word) != [3,6,6,6,6]:
            continue
        start = word.index(3)
        ids = names[i][start:] + names[i][:start]
        for target in ((1,0,1,0,1), (0,1,0,0,1), (1,0,0,1,0)):
            lengths = limit_lengths(matrix[:,:,0],matrix[:,:,1],ids,target)
            if lengths is None:
                raise ValueError(f"No proposed limit at face {i}, side lengths {target}")
            points = {ring[0]:(REAL(0),)*3}
            todo = [ring[0]]
            while todo:
                v = todo.pop()
                for q,j,d in neighbors[v]:
                    p = add(points[v],scale(d,lengths[j]))
                    if q in points:
                        assert points[q] == p
                    else:
                        points[q] = p
                        todo.append(q)
            assert points.keys() == neighbors.keys()
            for cycle,_,normal,_ in facets:
                origin = points[cycle[0]]
                for v,p in points.items():
                    h = dot(normal,sub(p,origin))
                    assert h == 0 if v in cycle else not REAL.gt(h,0)
        marked.append(i)
    assert marked
    return marked
