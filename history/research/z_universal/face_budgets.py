"""List every face inventory admitted by the vertex-angle totals and Euler.

The search uses only the five face words. A budget is (T, R, A, Z, P).
"""
from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pp_stratum.inventory import vertex_stars


def inventories(vertices=None, pentagons=None):
    """Generate (V, (T,R,A,Z,P)), allowing at most V=60 and P=12."""
    max_v = 60 if vertices is None else vertices
    max_p = 12 if pentagons is None else pentagons
    # A star has at most two obtuse angles. Distinct (right, obtuse) totals
    # thus occupy distinct bits throughout the computation.
    stride = 2*max_v + 1
    caps = range(4) if pentagons is None else [min(3,pentagons)]
    for cap in caps:
        lo = cap if pentagons is None else pentagons
        hi = min(max_p,12 if cap == 3 else cap)
        max_j, max_h = 5*hi, 24-2*lo
        steps = sorted({(s.pentagons,s.defect_units,stride*s.right+s.obtuse)
                        for s in vertex_stars() if s.pentagons<=cap})
        current = {(0,0):1}
        for v in range(1,max_v+1):
            following = defaultdict(int)
            for (j,h), bits in current.items():
                for j1,h1,shift in steps:
                    jj, hh = j+j1, h+h1
                    if jj<=max_j and hh<=max_h and 2*jj+5*hh<=120:
                        following[jj,hh] |= bits << shift
            current = following
            if not current:
                break
            if v<4 or vertices is not None and vertices!=v:
                continue
            for p in range(lo,hi+1):
                bits = current.get((5*p,24-2*p),0)
                if not bits or p>0 and v<6:
                    continue
                weight = 2*v-4-3*p
                for q in range(2,weight//2+1):
                    t = weight-2*q
                    # Four right angles per rectangle and two obtuse angles
                    # per oblique quadrilateral. Euler fixes the acute total.
                    for r in range(q-1):
                        u = q-r
                        if bits & (1 << (4*r*stride+2*u)):
                            for z in range(2,u+1):
                                yield v,(t,r,u-z,z,p)


def plan(vertices=None,pentagons=None):
    counts = Counter((v,budget[-1]) for v,budget in inventories(vertices,pentagons))
    return dict(exact_face_inventories=sum(counts.values()),vertex_pentagon_strata=len(counts),
                strata=[dict(vertices=v,pentagons=p,inventories=n)
                        for (v,p),n in sorted(counts.items())])
