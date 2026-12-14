"""Planted mixed-incidence coverage control for the collar and gluing filters.

Augment opposite faces of a regular dodecahedron by equilateral pentagonal
pyramids. Slice the second apex at the edge midpoints. Derive the collars
from that map, reflect it, and require its inventory to glue back to the map.
The diagram, integer inventory and gluing searches receive only its collars.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import math
import subprocess
from tempfile import TemporaryDirectory

import z3
from collar_inventory import inventories
from collar_search import angular_fixed_point, output_map
from collars import CollarTable, HERE, LABEL, diagram, pack
from eight_tri_glue import glue
from metric import face_records, geometry
from mixed_links import test


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def sub(u,v):
    return tuple(x-y for x,y in zip(u,v))


def cross(u,v):
    return tuple(u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in range(3))


def witness(cap_distance=3):
    phi=(1+z3.Sqrt(5))/2
    unit=z3.RealVal(1)
    exact=[tuple(unit*x for x in p) for p in product((-1,1),repeat=3)]
    for i in range(3):
        for u,v in product((-1,1),repeat=2):
            p=(0*unit,u/phi,v*phi)
            exact.append(p[i:]+p[:i])
    def approx(x):
        q=z3.simplify(x)
        return float(q.as_fraction() if z3.is_rational_value(q) else q.approx(14).as_fraction())
    points=[tuple(approx(x) for x in p) for p in exact]
    # The numerical hull only labels the algebraic coordinates. Every angle
    # and strict supporting plane is verified exactly before the test returns.
    facets=set()
    for i,j,k in combinations(range(20),3):
        normal=cross(sub(points[j],points[i]),sub(points[k],points[i]))
        d=[dot(normal,sub(p,points[i])) for p in points]
        if max(d)>1.e-8 and min(d)<-1.e-8:
            continue
        same=tuple(t for t,h in enumerate(d) if abs(h)<1.e-8)
        if len(same)==5:facets.add(same)
    assert len(facets)==12
    oriented=[]
    for f in sorted(facets):
        ring=[min(f)]
        while len(ring)<5:
            ring.append(min((t for t in f if t not in ring),key=lambda t:math.dist(points[t],points[ring[-1]])))
        a,b,c=[points[i] for i in ring[:3]]
        if dot(cross(sub(b,a),sub(c,a)),a)<0:ring.reverse()
        oriented.append(ring)
    base=oriented[0]
    distances={0:0}
    queue=[0]
    for j in queue:
        for k,r in enumerate(oriented):
            if k not in distances and len(set(r)&set(oriented[j]))==2:
                distances[k]=distances[j]+1
                queue.append(k)
    other=next(r for k,r in enumerate(oriented) if distances[k]==cap_distance)
    surface=[(r,[108]*5) for r in oriented if r not in (base,other)]
    center=tuple(sum(exact[v][j] for v in base)/5 for j in range(3))
    dsq=dot(center,center)
    side2=dot(sub(exact[base[1]],exact[base[0]]),sub(exact[base[1]],exact[base[0]]))
    height=z3.Sqrt(z3.simplify(side2-(3-dsq)))
    factor=1+height/z3.Sqrt(z3.simplify(dsq))
    apex=tuple(z3.simplify(x*factor) for x in center)
    second_apex=tuple(z3.simplify(factor*sum(exact[v][j] for v in other)/5) for j in range(3))
    exact.append(apex)
    new=[]
    for v in other:
        new.append(len(exact))
        exact.append(tuple(z3.simplify((x+y)/2) for x,y in zip(exact[v],second_apex)))
    for i in range(5):
        j=(i+1)%5
        surface.append(([base[i],base[j],20],[60]*3))
        surface.append(([other[i],other[j],new[j],new[i]],[60,60,120,120]))
    surface.append((new,[108]*5))
    coordinates=[dict(vertex=i,xyz=[z3.simplify(x).sexpr() for x in p]) for i,p in enumerate(exact)]
    return surface,coordinates


def collars(surface):
    turns={}
    for r,w in surface:
        for j,v in enumerate(r):turns[r[j-1],v]=r[(j+1)%len(r)],w[j]
    rows=[]
    for r,_ in surface:
        fans=[]
        for i,v in enumerate(r):
            start=x=r[i-1]
            s=[]
            while True:
                x,a=turns[x,v]
                s.append(a)
                if x==start:break
            fans.append(tuple(s))
        mirror=tuple((s[0],)+s[:0:-1] for s in fans[::-1])
        all_rows=[tuple(f[j:]+f[:j]) for f in (fans,mirror) for j in range(len(r))]
        rows.append(min(all_rows,key=lambda row:(tuple(s[0] for s in row),row)))
    return Counter(rows)


def audit(bins=32):
    surface,coordinates=witness()
    faces=face_records(surface)
    tested=geometry.verify_realization(faces,coordinates)
    fcounts=Counter(f['type'] for f in faces)
    check=collars(surface)
    reflected=[]
    for j,(vs,w) in enumerate(surface[::-1]):
        n=len(vs)
        order=[(j-i)%n for i in range(n)]
        reflected.append(([(7*vs[i]+3)%26 for i in order],[w[i] for i in order]))
    assert collars(reflected)==check
    table=CollarTable(fcounts)
    rings=sorted(check,key=lambda r:-len(r))
    for r in rings:
        kind=face_records([(list(range(len(r))),[s[0] for s in r])])[0]['type']
        assert table.contacts_ok(r,kind) and table.counts_ok(r)
        assert all(s in table.next[r[i-1],s[0]] for i,s in enumerate(r))
    domains,_=diagram(rings,bins,sum(len(r)==5 for r in rings))
    assert set(domains)==set(rings)
    rows,pairs=angular_fixed_point(pack(domains),bins,math.inf)
    assert len(rows)==len(rings)
    mult={i:check[tuple(tuple({3:60,4:90,5:108,6:120}[int(a)] for a in w) for w in row['fans'])]
          for i,row in enumerate(rows)}
    hist=Counter(sum(v in f['vertices'] and f['type']=='P' for f in faces) for v in range(26))
    counted=inventories(rows,pairs,fcounts,26,10)
    assert counted['exhausted'] and list(mult.items()) in counted['solutions']
    verdict=test(faces,bins)
    assert verdict['status']=='possible'
    assert test(reflected,bins)['status']=='possible'
    surface_labels=[(vs,[LABEL[a] for a in angles]) for vs,angles in surface]
    expected=output_map(surface_labels)['id']
    assert expected==output_map([(vs,[LABEL[a] for a in w]) for vs,w in reflected])['id']
    with TemporaryDirectory() as work:
        folder=Path(work);binary=folder/'glue'
        subprocess.run(['c++','-O3','-std=c++17',HERE.parent/'z_core_pilot/eight_tri_glue.cpp','-o',binary],check=True)
        res=glue(rows,mult,binary,100000,folder,vertices=26)
    ids={output_map(s)['id'] for s in res['maps']}
    assert expected in ids
    return dict(description='two opposite pentagonal pyramids on a regular dodecahedron, one tip bisected',
                planted_control=True,vertices=26,face_counts=fcounts,incident_pentagons=hist,
                exact_strict_support_checks=tested,fold_bins=bins,whole_surface_fold=verdict,
                reflection_and_relabel_preserve_collars_and_key=True,distinct_collar_rows=len(rings),
                planted_collar_multiplicities=[dict(words=row['fans'],n=mult[i]) for i,row in enumerate(rows)],
                compatible_multiplicity_vectors=len(counted['solutions']),gluing_nodes=res['states'],
                gluing_exhausted=res['exhausted'],rooted_closures=res['rooted'],distinct_marked_maps=len(ids),
                witness_recovered=expected,coordinates=coordinates,faces=faces)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    result=audit()
    a.output.write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ('coordinates','faces','planted_collar_multiplicities')})
