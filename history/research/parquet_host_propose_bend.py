"""Propose a replayable nonflatness proof for an integer-metric PP candidate.

The interval verifier is bundled with this project. Numerical proposal uses a
local BI-v4 producer installation and its built geometry-central library.
Coordinates of the numerical proposal alone never exclude a candidate.

Example: python3.10 research/parquet_host_propose_bend.py --exception 2b2f743d \
    --producer ~/Downloads/crp_bi_certifier_v4 -o /tmp/bend.json.gz
"""
import argparse
from fractions import Fraction
import gzip
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from parquet_decode_host import fingerprint, intrinsic_lengths, project_code
from parquet_host_intrinsic_bends import install_verifier, metric_input, replay


PROPOSER = '''
import json,sys
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import metric,produce
job=Path(sys.argv[2])
payload=json.loads((job/'metric.json').read_text())
metric.squared_chords={(a,b):q for a,b,q in payload['squared']}
metric.corner_angles={(frozenset(r),v):a for r,w in payload['facets'] for v,a in zip(r,w)}
f=json.loads((job/'cycles.json').read_text())
num=json.loads((job/'numerical.json').read_text())[0]
for name,estimate in [('original',dict(num,flips=[],triangles=metric.initial_metric(f)[0])),('flips',num)]:
    d=job/name
    d.mkdir(exist_ok=True)
    try:
        cert,report=produce.propose_metric(d,f,estimate,10)
    except (ValueError,ArithmeticError):
        continue
    if report['convex_metric_certified'] and any(row['nonzero_height_witnesses'] for row in report['faces']):
        (job/'result.json').write_bytes(cert.read_bytes())
        break
'''


def build_probe(folder, producer):
    source=(producer/'metric_probe.cpp').read_text()
    regular='double l = std::sin(M_PI * d / m) / std::sin(M_PI / m);'
    if source.count(regular)!=1:
        raise ValueError("expected BI v4 numerical probe")
    source=source.replace(regular, 'double q; if (!(in >> q) || q <= 0) return 3; double l=std::sqrt(q);')
    cpp=folder/'probe.cpp'
    cpp.write_text(source)
    includes=[producer,producer/'vendor/geometry-central/include',
              producer/'vendor/geometry-central/deps/happly',producer/'vendor/eigen']
    static=producer/'build/vendor/geometry-central/src/libgeometry-central.a'
    binary=folder/'probe'
    subprocess.run(['c++','-O2','-w','-std=c++17',*['-I'+str(p) for p in includes],
                    str(cpp),str(static),'-o',str(binary)],check=True)
    return binary


def propose(uid,facets,producer,timeout):
    lengths,sep=intrinsic_lengths(facets)
    if sep is not None:
        raise ValueError("infeasible length system; use its face length separation proof")
    sides=[]
    for (a,b),x in sorted(lengths.items()):
        try:
            value=int(repr(x))
        except ValueError as exc:
            raise ValueError("this producer expects integral side lengths") from exc
        if x!=value:
            raise ValueError("this producer expects integral side lengths")
        sides.append([a,b,value])
    with TemporaryDirectory() as directory:
        folder=Path(directory)
        install_verifier(folder)
        # Orient all rings consistently, retaining their first vertex for fan triangulation.
        program="import json,sys;sys.path.insert(0,sys.argv[1]);import metric;print(json.dumps(metric.orient_polygons(json.load(sys.stdin))))"
        result=subprocess.run([sys.executable,'-I','-B','-c',program,str(folder)],text=True,
                              input=json.dumps([r for r,w in facets]),capture_output=True,check=True)
        rings=json.loads(result.stdout)
        data=metric_input(facets,dict(polygons=rings),sides)
        (folder/'metric.json').write_text(json.dumps(data))
        (folder/'cycles.json').write_text(json.dumps(rings))
        tables={(a,b):q for a,b,q in data['squared']}
        n=1+max(max(r) for r in rings)
        lines=['1',f'{n} {len(rings)}']
        for r in rings:
            lines.append(' '.join(map(str,[len(r),*r])))
            lines.append(' '.join(str(tables[tuple(sorted(e))]) for e in combinations(r,2)))
        # Singletons make no unverified symmetry assumption about the metric.
        lines.extend([str(n),*(f'1 {i}' for i in range(n))])
        input_file=folder/'metric.txt'
        input_file.write_text('\n'.join(lines)+'\n')
        binary=build_probe(folder,producer)
        subprocess.run([str(binary),str(input_file),str(folder/'numerical.json'),
                        '3000','1e-8','1.5','1'],check=True,timeout=timeout)
        for name in ('produce','hull_proposal'):
            text=(producer/(name+'.py')).read_text()
            (folder/(name+'.py')).write_text(text.replace('max(160, 4 * digits + 80)','768'))
        subprocess.run([sys.executable,'-B','-c',PROPOSER,str(folder),str(folder)],check=True,
                       timeout=timeout,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        proof=folder/'result.json'
        if not proof.is_file():
            return None
        packet=dict(certificate=json.loads(proof.read_bytes()),lengths=sides)
    # Independent fresh-process replay of the exact chords, flips, convex root and facet height.
    return packet,replay(uid,facets,packet)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    cases=parser.add_mutually_exclusive_group(required=True)
    cases.add_argument('--input',type=Path,help='JSON object with facets in degrees')
    cases.add_argument('--exception',help='unique prefix of a saved exception ID')
    parser.add_argument('--producer',type=Path,required=True,help='built crp_bi_certifier_v4 installation')
    parser.add_argument('--timeout',type=int,default=30,help='seconds per numerical or certificate stage')
    parser.add_argument('-o','--output',type=Path,required=True)
    args=parser.parse_args()
    if args.exception:
        from parquet_host_saved_exceptions import pending_sources
        (uid,facets),=[(uid,f) for uid,_,_,f in pending_sources() if uid.startswith(args.exception)]
    else:
        facets=json.loads(args.input.read_bytes())['facets']
        uid=fingerprint(project_code(facets))
    try:
        result=propose(uid,facets,args.producer,args.timeout)
    except subprocess.TimeoutExpired:
        result=None
    if result is None:
        print("No certified bend; geometry remains undecided.")
    else:
        packet,summary=result
        args.output.write_bytes(gzip.compress(json.dumps({uid:packet},separators=(',',':')).encode(),mtime=0))
        print(uid,summary['face'],float(Fraction(summary['height'][0])))
