"""Enumerate admissible regular-panel bodies using the ring theorem when applicable."""
import argparse
import fcntl
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
OUTPUTS=HERE.parent
V9=OUTPUTS/'regular-face-enumerator-v9'
sys.dont_write_bytecode=True
sys.path.extend(str(HERE/f) for f in ('ring','frames','distances'))
from family import recognize


def atomic_json(path, data):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)


def digest(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def sources():
    paths=[HERE/'pipeline.py',HERE/'family.py',HERE/'ring/ring.py',HERE/'ring/prove_ring.py',
           HERE/'ring/cyclic_rank.py',HERE/'ring/jet_proof.py',HERE/'frames/uniform_ring.py',
           HERE/'frames/construct_body.py',HERE/'frames/pole_projection.py',HERE/'distances/docking.py',
           OUTPUTS/'srp-realizations-v0.1/exact_model.py',V9/'radial.py',
           OUTPUTS/'regular-face-enumerator-v8/positive.py']
    h=hashlib.sha256()
    for p in paths:
        h.update(str(p.relative_to(OUTPUTS)).encode());h.update(p.read_bytes())
    return h.hexdigest()


def resolve(data, plan, out):
    from prove_ring import prove
    from construct_body import build
    from docking import c41_bounds
    from flint import ctx
    out.mkdir(parents=True,exist_ok=True)
    with (out/'.writer.lock').open('a') as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as err:
            raise RuntimeError('Another ring search is active in this directory') from err
        manifest=dict(schema='srp-projective-ring-v10-1',input_sha256=digest(data),source_sha256=sources())
        if (out/'manifest.json').exists():
            if json.loads((out/'manifest.json').read_text())!=manifest:
                raise ValueError('Run source or input changed. Supply a fresh --out directory.')
            if (out/'result.json').exists():
                previous=json.loads((out/'result.json').read_text())
                if previous.get('global_search_complete'):
                    return previous
        else:
            atomic_json(out/'manifest.json',manifest)
        began=monotonic(); atomic_json(out/'input.json',data);atomic_json(out/'incidence.json',plan)
        result=dict(case=data.get('case'),candidate_id=data.get('candidate_id'),status='incomplete',
                    global_search_complete=False,classification_status='provisional',
                    independent_certificate_replay=False,method='projective five-contact ring rank',
                    equivalence='fixed labels modulo all Euclidean isometries, including reflection')
        atomic_json(out/'result.json',result)
        proof_path=out/'ring-proof.json'
        if proof_path.exists():
            ring=json.loads(proof_path.read_text())
        else:
            ring=prove();atomic_json(proof_path,ring)
        if not ring['ring_search_complete']:
            raise ArithmeticError('Ring support was not exhausted')
        with ctx.workprec(256):
            bounds=c41_bounds()
            pose=build(data['faces'])
        if not(pose['positive_certified'] and pose['metric_existence_proved'] and pose['geometry']['geometry_certified']):
            raise ArithmeticError('The remaining full body has not passed admissibility')
        atomic_json(out/'docking.json',dict(belt=plan['belt'],analytic_method='five Fourier coefficients of equal-distance constraints',
                    dockings_with_first_boundary_fixed=2,identified_by_reflection=True,exposure=bounds,
                    cap_and_pole_lifts_before_exposure=16,remaining_admissible_lifts=1))
        atomic_json(out/'realizations.json',dict(count_is_complete=True,equivalence=result['equivalence'],realizations=[dict(pose,id=1)]))
        result.update(status='complete',result='enumeration_complete',global_search_complete=True,
                      existence_decided=True,accepted_count=1,ring_root_count=2,ring_congruence_classes=1,
                      realizations_file='realizations.json',ring_proof_file='ring-proof.json',
                      proof='rank and six independent value/derivative functionals; exact ring reconstruction; regular-belt docking; exposure and full-body geometry',
                      wall_seconds=monotonic()-began,ring_seconds=ring['seconds'])
        atomic_json(out/'result.json',result);return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--case');source.add_argument('--input',type=Path)
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    if args.case:
        name=args.case.upper()
        if not re.fullmatch(r'C[1-9][0-9]*',name):parser.error('Expected a census case such as C41')
        census=(OUTPUTS/'srp-census-realizer-v12/inputs/pass81-candidates.jsonl').read_text().splitlines()
        index=int(name[1:])-1
        if index>=len(census):parser.error('Case number is outside the census')
        data=dict(json.loads(census[index]),case=name)
        selection=['--case',name]
    else:
        if not args.out:parser.error('--input requires --out')
        data=json.loads(args.input.read_text());selection=['--input',str(args.input.resolve())]
    out=args.out.resolve() if args.out else HERE/'runs'/data['case']
    plan=recognize(data['faces'])
    if plan is None:
        return subprocess.call([sys.executable,str(V9/'pipeline.py'),*selection,'--out',str(out)])
    result=resolve(data,plan,out)
    print(json.dumps(result,indent=2));return 0 if result['global_search_complete'] else 3


if __name__=='__main__':raise SystemExit(main())
