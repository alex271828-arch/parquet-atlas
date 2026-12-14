"""Independent one-pentagon, five-triangle, five-trapezoid experiment.

Exhaust the specified inventory blind. Test every surviving marked map against
explicit algebraic coordinates for the half-truncated pentagonal bipyramid.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
sys.path[:0] = [str(RESEARCH / 'pp40_blind/six_contacts'), str(RESEARCH / 'pp_stratum')]
from geometry_strict_edges import key, ANGLES
from polygon_hinges import make
from plantri_endpoint_check import rotations_to_faces
from geometry import verify_realization


def decode(line):
    rotation, *stars = line.split()
    rot = [[ord(c)-97 for c in ring] for ring in rotation.split(',')]
    faces, _ = rotations_to_faces(rot)
    return [dict(type={3:'T',4:'Z',5:'P'}[len(f)], vertices=f,
                 angles=[ANGLES[int(stars[v][rot[v].index(f[j-1])])] for j,v in enumerate(f)])
            for f in faces]


def coordinates(faces):
    """Return coordinates if the explicit convex solid fits this labelled map."""
    import z3
    cap, = [f['vertices'] for f in faces if f['type']=='P']
    adj = {v:set() for f in faces for v in f['vertices']}
    for f in faces:
        ring = f['vertices']
        for a,b in zip(ring,ring[1:]+ring[:1]):adj[a].add(b);adj[b].add(a)
    equator = []
    for v in cap:
        (other,) = adj[v] - set(cap)
        equator.append(other)
    assert len(set(equator))==5
    (apex,) = set(adj)-set(equator)-set(cap)
    sq5=z3.Sqrt(5); c=(sq5-1)/4; s=z3.Sqrt(1-c*c)
    h=(sq5-1)/2
    x,y=z3.RealVal(1),z3.RealVal(0)
    result={apex:(0,0,h)}
    for p,e in zip(cap,equator):
        result[p]=(x/2,y/2,-h/2);result[e]=(x,y,0)
        x,y=z3.simplify(c*x-s*y),z3.simplify(s*x+c*y)
    return [dict(vertex=v,xyz=[z3.simplify(q if isinstance(q,z3.ExprRef) else z3.RealVal(q)).sexpr()
                               for q in xyz]) for v,xyz in sorted(result.items())]


def witness(faces):
    points=coordinates(faces)
    return dict(faces=faces,coordinates=points,
                strict_support_tests=verify_realization(faces,points))


def experiment(plantri=None):
    start=monotonic()
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        if plantri is None:
            plantri=folder/'plantri'
            subprocess.run(['cc','-O3',str(RESEARCH/'vendor/plantri55/plantri.c'),'-o',plantri],check=True)
        worker=folder/'experiment'
        subprocess.run(['c++','-std=c++17','-O3',HERE/'mixed_control_maps.cpp','-o',worker],check=True)
        bounds=folder/'dihedral-intervals'
        bounds.write_text(''.join(f'{key(w)} {a} {b}\n' for w,(a,b) in make().items()))
        with subprocess.Popen([plantri,'-pc3m3f5e20:20a','11'],stdout=subprocess.PIPE) as generator:
            counted=subprocess.run([worker,bounds],stdin=generator.stdout,text=True,capture_output=True,check=True)
            generator.stdout.close()
            if generator.wait():raise RuntimeError('plantri failed')
    names=['plane_maps','inventory_hosts','markings','strict_vertex_pass','shared_fold_pass']
    counts=dict(zip(names,map(int,counted.stderr.split())))
    maps=[witness(decode(line)) for line in counted.stdout.splitlines()]
    assert len(maps)==counts['shared_fold_pass']==1
    return dict(inventory=dict(V=11,P=1,T=5,Z=5),counts=counts,maps=maps,
                elapsed_seconds=round(monotonic()-start,2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--plantri',type=Path,help='use an installed plantri 5.5 executable')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    r=experiment(a.plantri.resolve() if a.plantri else None)
    a.output.write_text(json.dumps(r,indent=2)+'\n')
    print(r['inventory'],r['counts'],r['maps'][0]['strict_support_tests'],r['elapsed_seconds'])
