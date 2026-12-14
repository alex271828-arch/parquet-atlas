"""Construct a positive exact metric witness for a terminal decagonal-rim map.

The floating point linear program only proposes free edge lengths. The kernel
solve, shared edge vectors, spatial closure and supporting planes are checked
over the real algebraic numbers. A dual proof that the intrinsic closure
equations have no strictly positive solution applies to every framing.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache

import numpy as np
from flint import ctx
from flint.types._gr import gr_fexpr_ctx
from scipy.optimize import linprog

from parquet_f_cap_witnesses import add, scale, sub
from parquet_hp_outer import ball
from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL, trig
from parquet_rim8_frames import neg
from parquet_rim10_search_links import vector


@cache
def intrinsic_steps(word):
    """Use the independent planar basis 1,z, with z a primitive m-th root."""
    if len(set(word)) == 1 and len(word) == word[0]:
        m = word[0]
    elif set(word) == {3,6}:
        m = 6
    else:
        raise ValueError("This face word needs a separate parquet dissection proof")
    if sum(Fraction(1,k) for k in word) != 1:
        raise ValueError("A face's exterior turns do not add to a full turn")
    twice_cos = -2*trig(m,True)[0]
    u,v = REAL(1),REAL(0)
    steps = []
    for k in word[1:]+word[:1]:
        steps.append((u,v))
        for _ in range(m//k):
            # z^2 = 2 cos(2 pi/m) z - 1.
            u,v = -v,u+twice_cos*v
    return tuple(steps)


def echelon(rows):
    """Sparse exact row elimination over the algebraic numbers."""
    pivots = {}
    for source in rows:
        row = source.copy()
        while row:
            j = min(row)
            coeff = row.pop(j)
            if j not in pivots:
                pivots[j] = {k:v/coeff for k,v in row.items()}
                break
            for k,v in pivots[j].items():
                value = row.get(k,0) - coeff*v
                if value == 0:
                    row.pop(k,None)
                else:
                    row[k] = value
    return pivots


def kernel_proposal(approx, pivots, denominator):
    values = [REAL(int(round(x*denominator)))/denominator for x in approx]
    for j,tail in sorted(pivots.items(),reverse=True):
        values[j] = -sum((v*values[k] for k,v in tail.items()),REAL(0))
    return values


def exact_expression(x):
    expr = gr_fexpr_ctx.new()(x)
    if REAL(expr)!=x:
        raise ArithmeticError("Could not serialize an algebraic number exactly")
    return repr(expr)


class ImpossibleLengths(Exception):
    """The following multipliers prove that every metric on this map is impossible."""

    def __init__(self, multipliers, positive_edge):
        super().__init__("No positive lengths solve the intrinsic face closures")
        self.multipliers = multipliers
        self.positive_edge = positive_edge


def dual_obstruction(rows, matrix):
    """Seek y with A^T y >= 0 and at least one strict component (Gordan's alternative).

    A numerical dual only proposes zero coordinates. Enforce those coordinates
    exactly in the transpose, reconstruct y, and verify every sign before use.
    """
    m,n = matrix.shape
    dual = linprog(np.zeros(m),A_ub=-matrix.T,b_ub=np.zeros(n),
                   A_eq=matrix.sum(axis=1)[None,:],b_eq=[1],
                   bounds=(None,None),method="highs")
    if not dual.success:
        return
    columns = [{} for _ in range(n)]
    for i,row in enumerate(rows):
        for j,value in row.items():
            columns[j][i] = value
    proposal = matrix.T @ dual.x
    for cutoff in (1e-9,1e-12,1e-6):
        pivots = echelon(col for col,z in zip(columns,proposal) if z<=cutoff)
        for denominator in (1,4,100,10**6,10**10,10**14):
            y = kernel_proposal(dual.x,pivots,denominator)
            signs = [REAL.cmp(sum((c*y[i] for i,c in col.items()),REAL(0)),0) for col in columns]
            if min(signs)>=0 and max(signs)>0:
                raise ImpossibleLengths(y,signs.index(1))


def positive_lengths(rows, n):
    matrix = np.zeros((len(rows),n))
    for i,row in enumerate(rows):
        for j,value in row.items():
            matrix[i,j] = float(ball(value))
    proposal = linprog(np.ones(n),A_eq=matrix,b_eq=np.zeros(len(rows)),
                       bounds=(1,None),method="highs")
    if not proposal.success:
        dual_obstruction(rows,matrix)
        raise ValueError("The numerical search did not propose positive shared lengths")
    pivots = echelon(rows)
    for denominator in (1,4,100,10**6,10**10,10**14):
        lengths = kernel_proposal(proposal.x,pivots,denominator)
        if all(REAL.gt(x,0) for x in lengths):
            if any(sum((v*lengths[k] for k,v in row.items()),REAL(0)) != 0 for row in rows):
                raise ArithmeticError("Exact kernel reconstruction failed")
            return lengths
    dual_obstruction(rows,matrix)
    raise ValueError("The reconstructed solution did not certify strict positivity")


def intrinsic_system(facets):
    edges, rows, uses = {}, [], defaultdict(int)
    for face in facets:
        if len(face.ring)!=len(face.word) or len(face.ring)!=len(set(face.ring)):
            raise ValueError("A labelled facet lacks a simple boundary cycle")
        closure = ({},{})
        steps = intrinsic_steps(face.word)
        for (a,b),pair in zip(zip(face.ring,face.ring[1:]+face.ring[:1]),steps):
            j = edges.setdefault(tuple(sorted((a,b))),len(edges))
            uses[a,b] += 1
            for row,coeff in zip(closure,pair):
                if coeff != 0:
                    row[j] = coeff
        rows.extend(closure)
    if any(count!=1 or uses.get((b,a))!=1 for (a,b),count in uses.items()):
        raise ValueError("The directed edges do not pair on a closed surface")
    return edges,rows


def spatial_witness(facets, edges, lengths):
    rays = {}
    for face in facets:
        normal = vector(face.normal)
        if dot(normal,normal) != 1:
            raise ValueError("Nonunit supporting normal")
        for i,(a,b) in enumerate(zip(face.ring,face.ring[1:]+face.ring[:1])):
            ray = vector(face.directions[i])
            prev = vector(face.directions[i-1])
            c,s = trig(face.word[i],True)
            if dot(ray,ray)!=1 or dot(normal,ray)!=0 or dot(prev,ray)!=-c or dot(normal,cross(prev,ray))!=s:
                raise ValueError("A framed edge direction disagrees with its labelled corner")
            edge = tuple(sorted((a,b)))
            direction = ray if a<b else neg(ray)
            if rays.setdefault(edge,direction) != direction:
                raise ValueError("The two directions of a shared edge disagree")
    neighbors = defaultdict(list)
    for (a,b),j in edges.items():
        step = scale(rays[a,b],lengths[j])
        neighbors[a].append((b,step))
        neighbors[b].append((a,neg(step)))
    if len(neighbors)-len(edges)+len(facets)!=2:
        raise ValueError("Incorrect Euler characteristic")
    root = min(neighbors)
    points = {root:(REAL(0),)*3}
    pending = [root]
    while pending:
        a = pending.pop()
        for b,step in neighbors[a]:
            point = add(points[a],step)
            if b not in points:
                points[b] = point
                pending.append(b)
            elif points[b]!=point:
                raise ValueError("A spatial edge cycle fails to close exactly")
    if len(points)!=len(neighbors):
        raise ValueError("The terminal surface is disconnected")
    boxes = {v:tuple(map(ball,p)) for v,p in points.items()}
    for face in facets:
        first = face.ring[0]
        normal = vector(face.normal)
        normal_box = tuple(map(ball,normal))
        for v in points:
            if v in face.ring:
                if dot(normal,sub(points[v],points[first]))!=0:
                    raise ValueError("A facet is nonplanar")
            elif not dot(normal_box,sub(boxes[v],boxes[first]))<0:
                if not REAL.lt(dot(normal,sub(points[v],points[first])),0):
                    raise ValueError("A vertex fails strict supporting-plane separation")
    return points


def certify_realization(facets):
    """Certify an embedding or a frame-independent intrinsic obstruction, or return unverified.

    Four equilateral side triangles force every edge of their quadrilateral
    base to have equal length. The following non-rhombic base therefore fails
    before any spatial frame is needed.

    >>> from parquet_rim10_search_topology import Facet
    >>> base = Facet((0,1,2,3),(3,3,6,6),(),())
    >>> sides = [Facet(((i+1)%4,i,4),(3,)*3,(),()) for i in range(4)]
    >>> certify_realization([base,*sides])["status"]
    'infeasible'
    """
    face_data = [{"vertices":f.ring,"angles":f.word} for f in facets]
    with ctx.workprec(192):
        try:
            edges,rows = intrinsic_system(facets)
            lengths = positive_lengths(rows,len(edges))
            points = spatial_witness(facets,edges,lengths)
        except ImpossibleLengths as exc:
            dual = [exact_expression(y) for y in exc.multipliers]
            return {"status":"infeasible","reason":str(exc),"facets":face_data,
                    "certificate":"Gordan alternative: A is the intrinsic closure matrix "
                        "with two rows per face from intrinsic_steps. A^T y is nonnegative "
                        "and has a strictly positive entry at the indicated edge.",
                    "multipliers_by_face":[dual[i:i+2] for i in range(0,len(dual),2)],
                    "positive_edge":list(edges)[exc.positive_edge]}
        except ValueError as exc:
            return {"status":"unverified","reason":str(exc)}
        return {"status":"realized","coordinate_format":"FLINT fexpr (exact real algebraic numbers)",
                "vertices":[{"id":v,"xyz":[exact_expression(x) for x in p]}
                            for v,p in sorted(points.items())],
                "facets":face_data,
                "parquet_certificate":"Equiangular faces are single tiles. On each mixed face, "
                    "clip a sufficiently small equilateral triangle at every 60-degree corner. "
                    "The remainder is an equiangular hexagon."}
