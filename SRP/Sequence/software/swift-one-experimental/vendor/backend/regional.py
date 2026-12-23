"""Recognize a rigid region in the input and run the established belt-and-island enumerator."""
import argparse
import hashlib
import sys
from pathlib import Path
from time import monotonic

from reference import SOFTWARE, read, report, save, software_identity

BACKEND = SOFTWARE/'srp-census-realizer-v12'
CHECKPOINT = 'work/candidate-000/checkpoint.json'
ROUTE = 'rigid islands and connecting belts'


def plan(faces):
    """Return one necessary finite seed, with no label or symmetry quotient."""
    if sum(len(f)==5 for f in faces)<2:
        return None
    if str(BACKEND) not in sys.path:
        sys.path.insert(0,str(BACKEND))
    from corona_incidence import corona_patterns
    candidates=corona_patterns(faces)
    if candidates:
        return dict(seed=candidates[0],eligible_seeds=len(candidates))
    return None


def run(source,out):
    start=monotonic()
    faces=read(source)['faces']
    chosen=plan(faces)
    if chosen is None or chosen!=read(out/'plan.json'):
        raise ValueError('Regional seed does not match the input')
    from general_routes import exact_modules
    exact_modules()  # Load the packaged real-algebraic runtime before importing v12.
    from srp_realizer.runner import run_candidate, UnresolvedCase
    from regional_leaf import classify_leaf

    checkpoint=out/CHECKPOINT
    work=out/'work'
    def checksum(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    manifest=dict(input_sha256=checksum(source),program_sha256=software_identity(),
                  plan_sha256=checksum(out/'plan.json'))
    stamp=out/'manifest.json'
    if stamp.exists() and read(stamp)!=manifest:
        raise ValueError('Different input, seed or software for regional continuation')
    save(stamp,manifest)
    try:
        result=run_candidate(dict(faces=faces),0,work,resume=checkpoint.exists(),
                             leaf_policy=classify_leaf)
        complete=result['complete']
        reason='All seed and assembly branches exhausted'
    except UnresolvedCase as error:
        complete=False
        reason=error.reason
    state=read(checkpoint)
    evidence=['plan.json',CHECKPOINT]
    for filename in ('seed.json','class-exclusion.json','result.json'):
        path=checkpoint.parent/filename
        if path.exists():evidence.append(str(path.relative_to(out)))
    # The native checkpoint retains all branch-local exclusion records.
    for path in sorted(checkpoint.parent.glob('branch-exclusion-*.json')):
        evidence.append(str(path.relative_to(out)))
    save(out/'evidence.json',{f:checksum(out/f) for f in evidence})
    return report(out,sorted(set().union(*faces)),
                  dict(route=ROUTE,global_search_complete=complete,realizations=state['bodies'],
                       reason=reason,pending=0 if complete else len(state['queue'])+len(state['pending']),
                       evidence=['evidence.json',*evidence]),start)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    raise SystemExit(run(args.input,args.out))
