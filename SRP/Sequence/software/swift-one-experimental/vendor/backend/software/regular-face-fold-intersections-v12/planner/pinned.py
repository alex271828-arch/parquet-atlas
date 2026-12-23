"""Exact hinge tangents forced by trivalent and alternating vertex links."""
from collections import defaultdict, deque
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

from plan import alternating, normalized, topology
from holonomy import z
from universal_exact.model import turn
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from exact_pair import exact_bounds


def real(x):
    return z.simplify(x)


def positive(a):
    value=real(a>0)
    if z.is_true(value):return True
    if z.is_false(value):return False
    raise ArithmeticError('Expected a determined real algebraic comparison')


def equal(a,b):
    value=real(a==b)
    if z.is_true(value):return True
    if z.is_false(value):return False
    raise ArithmeticError('Expected two concrete real algebraic numbers')


@lru_cache(maxsize=256)
def sector(n):
    constraints=[]
    u=turn(n,constraints)
    if constraints:
        solver=z.Tactic('qfnra-nlsat').solver()
        solver.add(*constraints)
        if solver.check()!=z.sat:
            raise ArithmeticError('Physical polygon root could not be evaluated')
        u=solver.model().eval(u)
    c=real(-u/2)
    s=real(z.Sqrt(1-c*c))
    return c,s,real(s/(1+c))


def local_equations(faces,stars):
    """Each graph edge states t_next = factor * t_current**exponent."""
    adjacency=defaultdict(list)
    anchors=defaultdict(list)
    for v,star in stars.items():
        sizes=[len(faces[f]) for _,_,f in star]
        edges=[tuple(sorted((v,a))) for a,_,_ in star]
        if len(star)==3:
            for i,e in enumerate(edges):
                a,sa,_=sector(sizes[i-1])
                b,sb,_=sector(sizes[i])
                c=sector(sizes[(i+1)%3])[0]
                cosine=real((a*b-c)/(sa*sb))
                if not positive(1-cosine) or not positive(1+cosine):
                    return None
                t=real(z.Sqrt((1-cosine)/(1+cosine)))
                anchors[e].append((v,t))
        elif alternating(faces,star):
            a,b=[sector(n)[2] for n in sizes[:2]]
            k=real((1-a*b)/(1+a*b))
            if not positive(k):
                return None
            for i,e in enumerate(edges):
                # Every cyclic pair appears in both directions.
                adjacency[e].append((edges[(i+1)%4],k,-1,v))
                adjacency[e].append((edges[(i-1)%4],k,-1,v))
                adjacency[e].append((edges[(i+2)%4],z.RealVal(1),1,v))
    return adjacency,anchors


def cover(cycles):
    """One projected positive pair (or a contradiction) from incidence alone.

    A component with no reversing walk and no anchor may still move. Only
    pinned components are projected; their common seed pair covers every body.
    """
    start=monotonic()
    norm,labels=normalized(cycles)
    oriented,stars,edges=topology(norm)
    equations=local_equations(oriented,stars)
    if equations is None:
        return None
    adjacency,anchors=equations
    if not anchors and not adjacency:
        return None
    result=dict(complete=True,method='pinned_fold_components',labels=labels,
                faces_sha256=sha256(json.dumps(cycles,separators=(',',':')).encode()).hexdigest(),
                scope='Necessary positive fold coordinates up to global reflection; full-body tests follow.',
                roots=[],components=[],pinned_folds=[],pending_cells=0)
    def contradiction(reason,edge,vertex):
        result.update(seed_edges=edges[:2],root_enclosures=0,pinned_folds=[],
                      obstruction=dict(reason=reason,edge=edge,vertex=vertex),
                      seconds=monotonic()-start)
        return result

    seen=set()
    pinned={}
    for root in sorted(set(anchors)|set(adjacency)):
        if root in seen:
            continue
        base=None
        pin_vertex=None
        form={root:(z.RealVal(1),1)}
        queue=deque([root])
        while queue:
            e=queue.popleft()
            w,s=form[e]   # t_e = w * X^s, with X positive.
            def assign(value,vertex):
                nonlocal base,pin_vertex
                if base is not None and not equal(base,value):
                    return False
                if base is None:base,pin_vertex=value,vertex
                return True
            for vertex,t in anchors[e]:
                if not assign(real(t/w if s==1 else w/t),vertex):
                    return contradiction('incompatible positive tangent pins',e,vertex)
            for f,k,a,vertex in adjacency[e]:
                b=real(k*w if a==1 else k/w)
                exponent=a*s
                if f not in form:
                    form[f]=(b,exponent);queue.append(f)
                    continue
                # Previously t_f = c * X^j. This closed walk is either a
                # scalar consistency identity or a new positive square pin.
                c,j=form[f]
                if exponent==j:
                    if not equal(c,b):
                        return contradiction('unequal multipliers on a closed contact walk',f,vertex)
                else:
                    value=real(z.Sqrt(c/b if exponent==1 else b/c))
                    if not assign(value,vertex):
                        return contradiction('incompatible positive root on a reversing contact walk',f,vertex)
        seen.update(form)
        result['components'].append(dict(representative=root,size=len(form),
                                         pinned=base is not None,pin_vertex=pin_vertex))
        if base is not None:
            for e,(w,s) in form.items():
                pinned[e]=real(w*base if s==1 else w/base)
    if len(pinned)<2:
        return None
    seeds=sorted(pinned)[:2]
    values=[pinned[e] for e in seeds]
    result.update(seed_edges=seeds,pinned_folds=[[a,b,x.sexpr()] for (a,b),x in sorted(pinned.items())],
                  all_folds_pinned=len(pinned)==len(edges),
                  roots=[dict(exact_seed=[x.sexpr() for x in values],seed_intervals=[exact_bounds(x) for x in values])],
                  equations=[dict(variable=name,equal_to=x.sexpr()) for name,x in zip(('u','v'),values)],
                  root_enclosures=1,seconds=monotonic()-start)
    return result
