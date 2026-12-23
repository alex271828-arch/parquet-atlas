#!/usr/bin/env python3
"""Enumerate SRP realizations of closed classes supplied by a census."""
from pathlib import Path
import argparse
import hashlib
import json
from srp_realizer.runner import (run_candidate, atomic_json, UnresolvedCase,
                                 preflight_candidate, source_fingerprint)
from srp_realizer.congruence import deduplicate_collection
from srp_realizer.congruence import CongruenceUndecided
from srp_realizer.arithmetic import Undecided


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--census',required=True,type=Path,help='Closed candidate JSONL, one class per row')
    parser.add_argument('--pass',dest='pass_number',type=int,help='Pass label for the supplied census (no reinterpretation)')
    parser.add_argument('--candidates',help='One-based census rows, e.g. 1,5,15; default: all rows')
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--resume',action='store_true',help='Resume interrupted matching checkpoints; unresolved halted checkpoints stop immediately')
    parser.add_argument('--algebra-seconds',type=float,default=None,
                        help='Optional algebra attempt limit; an unresolved branch stops the run. Default: unlimited.')
    parser.add_argument('--precision',type=int,default=192)
    args = parser.parse_args()
    raw = args.census.read_bytes()
    rows = [json.loads(line) for line in raw.decode().splitlines() if line.strip()]
    selected = sorted({int(x) for x in args.candidates.split(',')}) if args.candidates else list(range(1,len(rows)+1))
    if not selected or min(selected)<1 or max(selected)>len(rows):
        parser.error('Candidate numbers must be one-based rows of the supplied census')
    # A rejected rerun must leave the previous completed/failed summary intact.
    fingerprint = source_fingerprint()
    for number in selected:
        preflight_candidate(rows[number-1],number,args.out,resume=args.resume,
                            fingerprint=fingerprint)
    args.out.mkdir(parents=True,exist_ok=True)
    results = []
    summary = dict(pass_number=args.pass_number,census=str(args.census.resolve()),
        census_sha256=hashlib.sha256(raw).hexdigest(),census_classes=len(rows),selected_candidates=selected,
        processed_candidates=[],entire_census_selected=selected==list(range(1,len(rows)+1)),
        status='running',class_search_complete=False,selected_run_complete=False,
        pass_complete=False,classification_complete=False,candidates=[],
        orientation_convention='Orientation-preserving isometry, with both enantiomers when chiral.')
    atomic_json(args.out/'summary.json',summary)

    def halt_summary(error):
        failure = dict(status='halted',candidate_number=error.candidate,branch=error.branch,
                       operation=error.operation,reason=error.reason,checkpoint=error.checkpoint)
        atomic_json(args.out/'failure.json',failure)
        summary.update(status='halted',selected_run_complete=False,pass_complete=False,
                       classification_complete=False,failure=failure)
        atomic_json(args.out/'summary.json',summary)

    for number in selected:
        try:
            result = run_candidate(rows[number-1],number,args.out,resume=args.resume,
                                   algebra_seconds=args.algebra_seconds,precision=args.precision)
            if not result.get('complete'):
                raise UnresolvedCase(number,None,'candidate completion',
                                     'Candidate returned an unresolved result',
                                     args.out/f'candidate-{number:03d}'/'checkpoint.json')
        except UnresolvedCase as error:
            halt_summary(error)
            raise
        results.append(result)
        summary.update(processed_candidates=[x['candidate_number'] for x in results],
            class_search_complete=len(results)==len(selected) and all(x['complete'] for x in results),
            candidates=[{k:x[k] for k in ['candidate_number','complete','srp_count','count_is_exact',
                                        'pending_branches','completed_labelled_bodies','maximum_growth_depth',
                                        'fm_calls','component_assembly_calls','degree_profile',
                                        'class_excluded','closed_kernel_tests','closed_kernel_exclusions',
                                        'geometry_policy','elapsed_seconds']}
                        for x in results])
        atomic_json(args.out/'summary.json',summary)
    entries = [dict(body,faces=rows[result['candidate_number']-1]['faces'],
                    candidate_number=result['candidate_number'],candidate_id=result['candidate_id'])
               for result in results for body in result['certified_realizations']]
    try:
        collection = deduplicate_collection(entries)
        if collection.get('complete') is not True:
            raise CongruenceUndecided(collection.get('reason','Global congruence unresolved'))
    except Exception as error:
        failure = UnresolvedCase(None,None,'global congruence',
                                 f'{type(error).__name__}: {error}',args.out/'summary.json')
        halt_summary(failure)
        raise failure from error
    atomic_json(args.out/'classification.json',collection)
    temporary = args.out/'realizations.jsonl.tmp'
    temporary.write_text(''.join(json.dumps(x,separators=(',',':'))+'\n' for x in collection['representatives']))
    temporary.replace(args.out/'realizations.jsonl')
    summary.update(status='complete',classification_complete=True,
                   selected_run_complete=summary['class_search_complete'],
                   pass_complete=summary['entire_census_selected'] and summary['class_search_complete'],
                   unique_srp_count=collection['orientation_preserving_class_count'],
                   count_is_exact_for_selected_candidates=summary['class_search_complete'],
                   duplicates_across_census_rows_removed=collection['duplicates_removed'])
    atomic_json(args.out/'summary.json',summary)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
