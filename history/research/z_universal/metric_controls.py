"""Exact metric and shared-pentagon controls for the uniform pass Z pipeline."""
import argparse
import json
from pathlib import Path
import sys

from metric import geometry, verify
sys.path.insert(0,str(Path(geometry.__file__).parent))
from geometry_controls import frustum, flat_seam
from fixed_metric import decide
from mixed_links import test as compatible_links


def dodecahedral_cycles():
    # The generalized Petersen graph G(10,2). Its simple 5-cycles are its facets.
    edges={(i,(i+1)%10) for i in range(10)}
    edges.update((i,10+i) for i in range(10))
    edges.update((10+i,10+(i+2)%10) for i in range(10))
    adjacent={v:set() for v in range(20)}
    for a,b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    pentagons=[]
    def extend(ring):
        if len(ring)==5:
            if ring[0] in adjacent[ring[-1]] and ring[1]<ring[-1]:
                pentagons.append(ring)
            return
        for v in sorted(adjacent[ring[-1]]):
            if v>ring[0] and v not in ring:
                extend(ring+[v])
    for v in adjacent:
        extend([v])
    assert len(pentagons)==12
    return adjacent,pentagons


def run():
    tetrahedron=[dict(type='T',vertices=[v for v in range(4) if v!=skip],angles=[60]*3)
                 for skip in range(4)]
    result={}
    for name,faces,positive in [('tetrahedron',tetrahedron,True),
                                ('triangular frustum',frustum(3),True),
                                ('forced flat seam',flat_seam(),False)]:
        value=decide(faces,geometry,10000)
        assert value['status']==('realized' if positive else 'excluded'),(name,value)
        result[name]=dict(status=value['status'],stage=value['stage'])
        if positive:
            result[name]['replayed_strict_supports']=verify(faces,value['coordinates'])
    neighbors,rings=dodecahedral_cycles()
    def edge(i,j):
        return (min(i,j),max(i,j))
    ids={pair:i for i,pair in enumerate(sorted({edge(v,w) for v in neighbors for w in neighbors[v]}))}
    dodeca=[(r,[108]*5) for r in rings]
    rectified=[([ids[edge(r[j-1],v)] for j,v in enumerate(r)],[108]*5) for r in rings]
    rectified.extend(([ids[edge(v,w)] for w in sorted(others)],[60]*3) for v,others in neighbors.items())
    for name,faces,count in [('dodecahedron',dodeca,3),('icosidodecahedron',rectified,2)]:
        bins=(16,64)
        assert all(compatible_links(faces,n)['status']=='possible' for n in bins)
        result[name]=dict(survives=True,bins=bins,pentagons_per_vertex=count)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    report=json.dumps(run(),indent=2)
    if args.output:args.output.write_text(report+'\n')
    print(report)
