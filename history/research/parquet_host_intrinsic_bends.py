"""Verify a PP exclusion by a bent facet in a convex realization of an intrinsic metric.

If an angular map is realizable, any positive shared side lengths closing every
face are realizable with its same normal fan: give every oriented old edge the
new length and the old unit direction. Face closure and simple connectivity
integrate these vectors. On the old normal fan the new vertex gradients
define a continuous homogeneous piecewise-linear support function; each jump
across a wall is a positive multiple of its old jump. Convexity with strict
wall jumps gives a convex polyhedron with precisely the old normal fan.

Thus one convex realization of a closing metric with a provably bent original
face contradicts realizability of the marked type, by Alexandrov uniqueness.
The independent hull verifier uses rational interval arithmetic throughout.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output/parquet-host-decoder'
PACKETS = OUT / 'icosahedron-intrinsic-bend-certificates.json.gz'
V4 = ROOT / 'output/pp60-exhaust/bi-v4-verifier.tar.gz'
V4_SHA = '9d744e0813d605362a6451fbfeb69ded616d288c7547417f3659ffbe24faea19'
MODULES = ('metric','check','hull_metric','proof','field','exact_intervals')
METHOD = 'certified nonflat intrinsic metric'


def ring_key(ring):
    word=tuple(ring)
    return min(w[i:]+w[:i] for w in (word,word[::-1]) for i in range(len(w)))


def metric_input(facets, certificate, lengths):
    """Reconstruct and check every input chord before invoking the interval worker."""
    from parquet_decode_host import polygon_kind
    from parquet_host_distances import REAL, distance2, face_edges, flat_face, pair

    polygons=certificate['polygons']
    if (len(polygons)!=len(facets) or
            any(ring_key(p)!=ring_key(r) for p,(r,w) in zip(polygons,facets))):
        raise ValueError("certificate uses different faces or cyclic incidences")
    sides={}
    for a,b,n in lengths:
        if type(n) is not int or n<=0 or pair(a,b) in sides:
            raise ValueError("expected distinct positive integral side lengths")
        sides[pair(a,b)]=REAL(n)
    if set(sides)!={e for ring,_ in facets for e in face_edges(ring)}:
        raise ValueError("edge-length support differs from facet map")
    squared={}
    angle_sums={}
    for ring,word in facets:
        polygon_kind(word)
        # flat_face checks exact closure using FLINT before returning its planar coordinates.
        points=flat_face(ring,word,sides)
        for v,a in zip(ring,word):
            angle_sums[v]=angle_sums.get(v,0)+a
        for a,b in combinations(ring,2):
            edge=pair(a,b)
            length_sq=distance2(points[a],points[b])
            n=int(repr(length_sq))
            if length_sq!=REAL(n) or n<=0 or squared.setdefault(edge,n)!=n:
                raise ValueError("invalid or conflicting exact chord lengths")
    if any(s>=360 for s in angle_sums.values()):
        raise ValueError("input metric lacks strict positive vertex curvature")
    return dict(squared=[[a,b,k] for (a,b),k in sorted(squared.items())],facets=facets)


# Only the prescribed input geometry changes. No flip, hull support, metric
# equation, interval inequality, root-enclosure or height test is replaced.
EXACT_METRIC = '''def initial_metric(polygons):
    triangles = [[f[0],f[j],f[j+1]] for f in polygons for j in range(1,len(f)-1)]
    lengths = {edge(a,b): I(squared_chords[edge(a,b)]).sqrt()
               for triangle in triangles for a,b in combinations(triangle,2)}
    return triangles, lengths


'''
def install_verifier(directory):
    if hashlib.sha256(V4.read_bytes()).hexdigest()!=V4_SHA:
        raise ValueError("unexpected version of archived interval verifier")
    with tarfile.open(V4,'r:gz') as archive:
        for module in MODULES:
            name=module+'.py'
            source=archive.extractfile(name).read().decode()
            if module=='metric':
                p=source.index('def initial_metric(')
                q=source.index('def replay_flips(',p)
                source=source[:p]+EXACT_METRIC+source[q:]
                source=source.replace('Fraction(len(f) - 2, len(f))',
                                      'Fraction(corner_angles[frozenset(f),v],180)')
            if module=='check':
                source=source.replace('chord_squared(len(f), j - i).interval()',
                                      'iv.I(m.squared_chords[m.edge(f[i],f[j])])')
            (directory/name).write_text(source)


WORKER = '''
import json,sys
sys.path.insert(0,sys.argv[1])
import check,metric
data=json.load(open(sys.argv[2]))
cs=data['input']
metric.squared_chords={(a,b):q for a,b,q in cs['squared']}
metric.corner_angles={(frozenset(ring),v):a for ring,word in cs['facets'] for v,a in zip(ring,word)}
r=check.verify(data['certificate'])
if not (r['verified'] and r['convex_metric_certified']): raise ValueError("convex metric not certified")
print(json.dumps([{'face':f['face'],'vertices':f['vertices'], 'witness':w}
                  for f in r['faces'] for w in f['nonzero_height_witnesses']]))
'''


def replay(uid,facets,packet):
    from parquet_decode_host import fingerprint,project_code
    if fingerprint(project_code(facets))!=uid:
        raise ValueError("input angular map identity failed")
    cert=packet['certificate']
    true_input=metric_input(facets,cert,packet['lengths'])
    with TemporaryDirectory() as dirname:
        staging=Path(dirname)
        install_verifier(staging)
        job=staging/'job.json'
        job.write_text(json.dumps(dict(input=true_input,certificate=cert)))
        run=subprocess.run([sys.executable,'-I','-B','-c',WORKER,str(staging),str(job)],
                           text=True,capture_output=True,check=True)
    witnesses=json.loads(run.stdout)
    if not witnesses:
        raise ValueError("no rigorously bent original face")
    w=witnesses[0]
    ring=facets[w['face']][0]
    a,b=map(Fraction,w['witness']['signed_plane_distance'])
    if (ring_key(w['vertices'])!=ring_key(ring) or len(ring)<4 or
            w['witness']['vertex'] not in ring or a>b or not (a>0 or b<0)):
        raise ValueError("signed height does not prove noncoplanarity on this facet")
    return dict(status='excluded',method=METHOD,face=w['face'],plane_vertices=w['vertices'][:3],
                vertex=w['witness']['vertex'],height=w['witness']['signed_plane_distance'],
                verified_precision_bits=cert['bits'],verified_metric_flips=len(cert['flips']))


@lru_cache(maxsize=1)
def _registered():
    from parquet_decode_host import project_code
    from parquet_host_saved_exceptions import pending_sources
    with gzip.open(PACKETS, 'rt') as stream:
        packets=json.load(stream)
    return {uid:(f,project_code(f),packets[uid]) for uid,_,_,f in pending_sources() if uid in packets}


@lru_cache(maxsize=4)
def _verified(uid):
    facets,_,packet=_registered()[uid]
    return dict(replay(uid,facets,packet),certificate_map_id=uid,
                labels="Plane vertices and face number refer to the certificate input.")


def registered_bend(facets):
    """Match the complete marked map up to reflection, then replay its metric proof."""
    from parquet_decode_host import fingerprint,project_code
    counts = Counter(len(r) for r,_ in facets)
    # These necessary signatures avoid canonicalizing unrelated inputs.
    if (counts[3],counts[4]) not in {(14,12),(12,12),(12,14),(12,15)} or len(counts)!=2:
        return None
    code=project_code(facets)
    uid=fingerprint(code)
    entry=_registered().get(uid)
    if entry is None or entry[1]!=code:
        return None
    return _verified(uid)


def main():
    from parquet_host_saved_exceptions import pending_sources
    with gzip.open(PACKETS,'rt') as stream:
        packets=json.load(stream)
    cases={uid:f for uid,_,_,f in pending_sources() if uid in packets}
    if set(cases)!=set(packets):
        raise ValueError("unexpected map in archived bend packets")
    for uid,facets in sorted(cases.items()):
        answer=replay(uid,facets,packets[uid])
        print(uid,answer['face'],float(Fraction(answer['height'][0])),flush=True)


if __name__=='__main__':
    main()
