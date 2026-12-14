"""Blind local-first mixed-star collars for a prescribed inventory on T,R,A,Z,P.

The input is the multiplicity of each face word. A collar specifies the full
cyclic star at each vertex of its central facet. At an exterior facet, separate
contacts with pentagons must consume separate copies. A contact shared along
an edge counts once. An individual collar visits distinct vertices.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import product
from pathlib import Path
import json
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'z_core_pilot'))
from eight_collars_balance import canonical_edge, left, right, mirror, canonical_ring, LABEL
import polygon_hinges
from eight_collars_propagate import diagram
from eight_neighborhood import corona
from eight_tri_neighbors import propagate

WORDS={'T':(60,)*3,'R':(90,)*4,'A':(60,120)*2,'Z':(60,60,120,120),'P':(108,)*5}
LABELS={v:k for k,v in LABEL.items()}

@cache
def hinge_intervals():
    return polygon_hinges.make()

# At most two 120-degree sectors occur at one vertex, and V <= 60.
# An integer bit encodes both the number of right and of obtuse corners.
_STRIDE=121

@cache
def _vertex_steps(p_limit):
    from face_budgets import vertex_stars
    return tuple({(s.pentagons,s.defect_units,_STRIDE*s.right+s.obtuse)
                  for s in vertex_stars() if s.pentagons<=p_limit})

@cache
def _corner_totals(v,j,h,p_limit):
    if not v:
        return int(j==h==0)
    if j<0 or j>p_limit*v or h<max(0,v-j):
        return 0
    bits=0
    for dj,dh,shift in _vertex_steps(p_limit):
        if dj<=j and dh<=h:
            bits |= _corner_totals(v-1,j-dj,h-dh,p_limit)<<shift
    return bits


def star_key(s):
    return min(t[j:]+t[:j] for t in (s,s[::-1]) for j in range(len(s)))

def pack(dom):
    return [dict(fans=[''.join(str(LABEL[a]) for a in s) for s in r],edge_cells=edges)
            for r,edges in dom.items()]

class CollarTable:
    def __init__(self,inventory):
        self.inventory={k:v for k,v in inventory.items() if v>0}
        self.totals=Counter()
        for k,v in self.inventory.items():
            for a in WORDS[k]:self.totals[a]+=v
        darts=sum(self.totals.values())
        if darts%2:raise ValueError('odd total side count')
        self.vertices=2+darts//2-sum(self.inventory.values())
        words=[WORDS[k] for k in self.inventory]
        corners=sorted(self.totals)
        self.stars=tuple(w for n in (3,4,5) for w in product(corners,repeat=n)
                         if 2*max(w)<sum(w)<360 and w.count(108)<=self.inventory.get('P',0)
                         and all(w.count(a)<=self.totals[a] for a in set(w))
                         and 360-sum(w)-12*w.count(108)<=30*(24-2*self.inventory.get('P',0)))
        pairs={ (w[i],w[i-1]) for w in words for i in range(len(w))}
        iv=hinge_intervals()
        self.next=defaultdict(list)
        for u,v in product(self.stars,repeat=2):
            if (u[1],v[-1]) not in pairs:continue
            lo,hi=iv[left(u)];a,b=iv[v]
            if max(a,lo)<=min(b,hi):self.next[u,v[0]].append(v)
        self.same=defaultdict(list)
        for s in self.stars:self.same[s[0]].append(s)
        # Finite single-star inventories. For a facet with n distinct vertices
        # their remaining corner totals must fill exactly V-n other vertices.
        self.incs=tuple(sorted({tuple(w.count(a) for a in corners) for w in self.stars}))
        self.corners=corners
        p_limit=min(3,self.inventory.get('P',0))
        def attainable(count,totals):
            if min(totals)<0 or not 3*count<=sum(totals)<=5*count:return False
            a=dict(zip(corners,totals))
            j=a.get(108,0)
            h,rest=divmod(360*count-sum(angle*n for angle,n in a.items())-12*j,30)
            if rest or h<0 or 2*j+5*h>120:return False
            bit=_STRIDE*a.get(90,0)+a.get(120,0)
            return bool((_corner_totals(count,j,h,p_limit)>>bit)&1)
        self.attainable=attainable
        self._sector_counts={w:tuple(w.count(a) for a in corners) for w in self.stars}
        # Feasibility of the residual slots is necessary already at the first
        # vertex. Dropping these stars from adjacency lists preserves every collar.
        totals=tuple(self.totals[a] for a in corners)
        live={w for w,inc in self._sector_counts.items()
              if attainable(self.vertices-1,tuple(a-b for a,b in zip(totals,inc)))}
        self.next={key:tuple(w for w in options if w in live) for key,options in self.next.items()}
        self.same={a:tuple(w for w in options if w in live) for a,options in self.same.items()}

    def counts_ok(self,r):
        remain=tuple(self.totals[a]-sum(w.count(a) for w in r) for a in self.corners)
        return self.attainable(self.vertices-len(r),remain)

    def contacts_ok(self,r,kind):
        # Exterior pentagon incidences minus complete shared edges. Also for
        # a central P, omit its own occurrence when counting other pentagons.
        incidences=sum(w.count(108)-(kind=='P') for w in r)
        edges=sum(w[1]==108 for w in r)
        return incidences-edges<=self.inventory.get('P',0)-(kind=='P')

    def enumerate(self, deadline=None):
        visits=0
        for kind in self.inventory:
            face=WORDS[kind]
            # Pick least possible angle-word rotation first, then least collar
            # among all marked starts and reflections with that central word.
            face=min(face[j:]+face[:j] for j in range(len(face)))
            n=len(face)
            rotations={i for i in range(n) if face[i:]+face[:i]==face}
            reflections={i for i in range(n) if tuple(face[(i-k)%n] for k in range(n))==face}
            total=tuple(self.totals[a] for a in self.corners)
            @lru_cache(maxsize=8192)
            def fits(v,rem):
                return self.attainable(v,rem)
            def visit(r,remain):
                nonlocal visits
                visits+=1
                if deadline is not None and visits%2048==0 and monotonic()>deadline:
                    raise TimeoutError('angular collar generation time limit')
                if len(r)==n:
                    if r[0] not in self.next.get((r[-1],face[0]),()):return
                    if not self.contacts_ok(r,kind):return
                    reflected=tuple(mirror(w) for w in r[::-1])
                    if any(t[j:]+t[:j]<r for t in (r,reflected) for j in range(n)
                           if tuple(s[0] for s in t[j:]+t[:j])==face):return
                    yield kind,r
                    return
                i=len(r)
                for w in self.next.get((r[-1],face[i]),()) if r else self.same.get(face[0],()):
                    first=r[0] if r else w
                    if (i in rotations and w<first) or (i in reflections and mirror(w)<first):continue
                    left=tuple(a-b for a,b in zip(remain,self._sector_counts[w]))
                    if fits(self.vertices-i-1,left):
                        yield from visit(r+(w,),left)
            yield from visit((),total)
            fits.cache_clear()

def local(inventory,bins):
    start=monotonic(); table=CollarTable(inventory)
    typed=list(table.enumerate())
    counts=Counter(k for k,_ in typed)
    print('blind collars',len(table.stars),counts,'seconds',round(monotonic()-start,2),flush=True)
    if not bins:return dict(vertices=table.vertices,stars=len(table.stars),collars=counts)
    kinds={r:k for k,r in typed}
    rings=sorted(kinds,key=lambda r:-len(r))
    D,_=diagram(rings,bins,counts['P'])
    rows=pack(D)
    print('fold',Counter(kinds[r] for r in D),round(monotonic()-start,2),flush=True)
    return dict(vertices=table.vertices,inventory=table.inventory,stars=len(table.stars),collars=dict(counts),
                fold_counts=dict(Counter(kinds[r] for r in D)),bins=bins,rows=rows)

if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    for w in WORDS:p.add_argument('--'+w,type=int,default=0)
    p.add_argument('--bins',type=int,default=64);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();result=local({k:getattr(a,k) for k in WORDS},a.bins)
    a.output.write_text(json.dumps(result,separators=(',',':'))+'\n')
