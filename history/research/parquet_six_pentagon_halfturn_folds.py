"""Test the rooted fold boxes of an uncatalogued PP against a Cauchy half-turn.

This filter applies to a pair of long-base-glued trapezoids in a rigid face
metric. An orientation-preserving involution that preserves polygon metrics
must be a Euclidean half-turn in any convex realization. The midpoint of each
exchanged pair is on its rotation axis. Rebuild the root collar using Arb,
extend its coordinates by that rotation, and check the known face chords.
An open box or an inapplicable test leaves the map undecided.
"""
import argparse
from functools import cache
import json
from pathlib import Path

from flint import arb, ctx
import networkx as nx

from parquet_az345_filter import chords_and_dependencies, edge, encode, fixed_metric
from parquet_six_pentagon_high_two_z import (
    FINISH, OUT, bits, coords, dot, fr_at, patch, read)
from parquet_small_z_five_controls import marks
from parquet_small_z_shared_stars import ID


def interval(x):
    p,q,d=encode(x)
    return (p+q*(arb(5).sqrt()+1)/2)/d


def oriented_ring(r):
    return min(tuple(r[i:]+r[:i]) for i in range(len(r)))


def halfturns(faces,lengths,base):
    graph=nx.Graph()
    for (a,b),l in lengths.items():
        graph.add_edge(a,b,metric=tuple(encode(l)))
    graphs=nx.algorithms.isomorphism.GraphMatcher(
        graph,graph,edge_match=lambda a,b:a==b)
    actual={oriented_ring(r):w for r,w in faces}
    for g in graphs.isomorphisms_iter():
        if g[base[0]]!=base[1] or any(g[g[v]]!=v for v in g):
            continue
        # Graph automorphisms preserve the labelled face words as well as the
        # orientation. All lengths were used as edge colours.
        valid=True
        for r,w in faces:
            target=tuple(g[v] for v in r)
            other=next(((s,sw) for s,sw in faces if set(s)==set(target)),None)
            if other is None or oriented_ring(target) not in actual:
                valid=False
                break
            s,sw=other
            if any(w[j]!=sw[s.index(x)] for j,x in enumerate(target)):
                valid=False
                break
        if valid:yield g


def cell_graph(faces):
    graph=nx.Graph()
    for i,(ring,w) in enumerate(faces):
        f=('face',i)
        graph.add_node(f,colour=('face',len(w),i==0))
        for j,a in enumerate(ring):
            graph.add_node(a,colour='vertex')
            graph.add_edge(a,ring[j-1],angle=0)
            graph.add_edge(f,a,angle=w[j])
    return graph


def intersect_point(pts,k,box):
    if k in pts:
        if not all(x.overlaps(y) for x,y in zip(pts[k],box)):
            return False
        box=tuple(x.intersection(y) for x,y in zip(pts[k],box))
    pts[k]=box
    return True


def box_possible(fr,layout,base,g,chords):
    if fr is None:return False
    pts={layout[0][0][0]:(arb(0),)*3}
    for frame,(ring,word,lengths) in zip(fr,layout):
        for j,direction in enumerate(coords(frame,word)):
            a,b=ring[j],ring[(j+1)%len(ring)]
            box=tuple(x+lengths[j]*d for x,d in zip(pts[a],direction))
            if not intersect_point(pts,b,box):return False
    def midpoint(a,b):
        return tuple((x+y)/2 for x,y in zip(pts[a],pts[b]))
    origin=midpoint(*base)
    candidates=sorted(v for v in pts if g[v] in pts and v<g[v] and v not in base)
    for v in candidates:
        axis=tuple(a-b for a,b in zip(midpoint(v,g[v]),origin))
        norm=dot(axis,axis)
        if not norm>0:continue
        for v,p in list(pts.items()):
            delta=tuple(a-b for a,b in zip(p,origin))
            t=2*dot(axis,delta)/norm
            box=tuple(a+t*b-c for a,b,c in zip(origin,axis,delta))
            if not intersect_point(pts,g[v],box):return False
        break
    for (a,b),d in chords.items():
        if a in pts and b in pts:
            delta=tuple(x-y for x,y in zip(pts[a],pts[b]))
            if not dot(delta,delta).overlaps(d):return False
    return True


@cache
def library():
    table=read(OUT/'parquet-small-z-census.json.gz')['belts']
    names={tuple(map(tuple,row['ring'])):k for k,row in table.items()}
    return names,read(OUT/FINISH)['frontier'],read(OUT/'parquet-small-z-new-second.json.gz')['belts']


def test_root(faces,i,oriented,base,g,lengths,chords,depth):
    names,front,mesh=library()
    root=faces[i]
    actual=[root]+[f for j,f in enumerate(faces) if j!=i and set(root[0])&set(f[0])]
    actual_graph=cell_graph(actual)
    checks=[]
    for ring,word in sorted(set(oriented)):
        name=names.get(ring)
        mask=front.get(name,{}).get(word,0)
        if not mask:continue
        if not name.startswith('4455.'):return None
        fs=patch(ring,word)
        graph=nx.algorithms.isomorphism.GraphMatcher(
            cell_graph(fs),actual_graph,node_match=lambda a,b:a==b,edge_match=lambda a,b:a==b)
        mappings=list(graph.isomorphisms_iter())
        # An identified collar rim can have fewer graph nodes; this test
        # conservatively leaves such a map for another method.
        if not mappings:return None
        paths=[]
        for iso in mappings:
            layout=[]
            for vertices,w in fs:
                v=tuple(iso[a] for a in vertices)
                layout.append((v,w,[lengths[edge(a,v[(j+1)%len(v)])] for j,a in enumerate(v)]))
            boxes=[tuple(map(tuple,mesh[name]['boxes'][j])) for j in bits(mask)]
            stages=[len(boxes)]
            for level in range(depth+1):
                boxes=[box for box in boxes if box_possible(fr_at(name,ring,box),layout,base,g,chords)]
                stages.append(len(boxes))
                if not boxes:break
                if level==depth:return None
                children=[]
                for box in boxes:
                    j=min(range(len(box)),key=lambda t:box[t][1])
                    h,n=box[j]
                    children.extend(box[:j]+((2*h+b,2*n),)+box[j+1:] for b in (0,1))
                boxes=children
            paths.append(stages)
        checks.append(dict(belt=name,word=word,collar_identifications=paths))
    return checks or None


def exclude(faces,depth=6):
    faces=[(tuple(v),tuple(w)) for v,w in faces]
    zs=[i for i,(_,w) in enumerate(faces) if len(w)==4 and w[0]!=w[2]]
    if len(zs)!=2:return None
    bases=[tuple(x for x,a in zip(*faces[i]) if a==3) for i in zs]
    if set(bases[0])!=set(bases[1]):return None
    ans,lengths,dim=fixed_metric(faces)
    if ans!='positive' or dim!=1:return None
    g=next(halfturns(faces,lengths,bases[0]),None)
    if g is None:return None
    chords,_=chords_and_dependencies(faces,lengths)
    readings=iter(marks(faces,False))
    with ctx.workprec(144):
        lens={e:interval(x) for e,x in lengths.items()}
        distances={e:interval(x) for e,x in chords.items()}
        for i,base in zip(zs,bases):
            oriented=[]
            for _ in range(2):
                r,words=next(readings)
                oriented.append((r,''.join(str(ID[w]) for w in words)))
            proof=test_root(faces,i,oriented,base,g,lens,distances,depth)
            if proof:
                return dict(root=i,axis_base=base,vertex_image=sorted(g.items()),length_dimension=dim,
                            assumed_scope='uncatalogued PP',precision=144,checks=proof)
    return None


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('classification',type=Path)
    parser.add_argument('prefix')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    data=json.loads(args.classification.read_text())
    rec,=(r for order in data['orders'] for r in order['maps'] if r['id'].startswith(args.prefix))
    cert=exclude(rec['faces'])
    report={'id':rec['id'],'status':'excluded' if cert else 'open','certificate':cert}
    if args.output:args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))
