"""Greedy multi-circle necessary covers with safe finite reconstruction segments.

Parameter count is a construction count, never a dimension or finiteness claim.
Every exceptional circle and finite-step branch remains an executor obligation.
"""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from time import monotonic
import argparse
import json
import closure_planning as closure
import structural


def plan(faces, seed=None):
    start=monotonic(); data=structural.prepare(faces)
    seed=structural.plan(faces) if seed is None else seed
    current=seed; segments=[]
    while not current['complete']:
        choices=[]
        for parameter in closure.candidates(faces,current,data):
            reached=set(current['reached'])|set(parameter['added'])
            tail=structural.from_base(faces,current['base_face'],data,initial_known=reached)
            equations=closure.closures(faces,data,current,parameter,tail['steps'])
            # Closures from previous segments are retained separately. Current
            # closure() regards them as imposed for stage bookkeeping only.
            cost=(len(tail['unresolved_vertices']),not bool(equations),
                  equations[0]['stage'] if equations else 10**9,tail['binary_steps'],str(parameter))
            choices.append((cost,dict(parameter=parameter,tail=tail,closures=equations)))
        if not choices: break
        choices.sort(key=lambda c:c[0]); best=choices[0][1]
        if len(best['tail']['reached'])<=len(current['reached']):
            raise AssertionError('Parameter step must add a vertex')
        best['parameter_index']=len(segments)
        best['candidate_count']=len(choices)
        segments.append(best); current=best['tail']
    equation_pairs=[tuple(e['pair']) for segment in segments for stage in segment['closures'] for e in stage['equations']]
    if len(equation_pairs)!=len(set(equation_pairs)):
        raise AssertionError('Closure equation recorded twice')
    return dict(seed=seed,segments=segments,parameter_count=len(segments),
                complete=current['complete'],reached=current['reached'],unresolved_vertices=current['unresolved_vertices'],
                closure_equation_count=len(equation_pairs),binary_steps=seed['binary_steps']+sum(s['tail']['binary_steps'] for s in segments),
                seconds=monotonic()-start,
                scope='Necessary multi-circle cover with safe finite segments. Parameter count is not algebraic dimension. Closure equations may vanish identically; no finite-root, admissibility, or realization conclusion.')


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--catalogue',type=Path,required=True); parser.add_argument('--residual',type=Path,required=True); parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    raw=(args.catalogue/'manifest.json').read_bytes(); entries={e['alias']:e for e in json.loads(raw)['entries']}
    residual_raw=args.residual.read_bytes(); targets=[r for r in map(json.loads,residual_raw.splitlines()) if r['status']=='all_seed_sets_no_closure']
    start=monotonic(); histogram=Counter(); constraints=Counter(); stalled=[]; total_equations=0
    with (args.out/'multi-plans.jsonl').open('w') as out:
        for i,r in enumerate(targets,1):
            entry=entries[r['alias']]; blob=(args.catalogue/entry['input']).read_bytes()
            if sha256(blob).hexdigest()!=entry['input_sha256']: raise ValueError('Input identity changed')
            result=plan(json.loads(blob)['faces'],r['tested_seeds'][0]['seed'])
            result.update(alias=entry['alias'],case=entry['case'],source_sha256=entry['input_sha256'])
            out.write(json.dumps(result,separators=(',',':'))+'\n')
            histogram[result['parameter_count']]+=1; constraints[result['closure_equation_count']]+=1; total_equations+=result['closure_equation_count']
            if not result['complete']: stalled.append(entry['alias'])
            if i%100==0: out.flush(); print(json.dumps(dict(processed=i,parameter_histogram=dict(histogram),stalled=len(stalled),seconds=monotonic()-start)),flush=True)
    summary=dict(count=len(targets),complete_vertex_covers=len(targets)-len(stalled),stalled=stalled,
                 parameter_histogram=dict(sorted(histogram.items())),closure_equation_histogram=dict(sorted(constraints.items())),
                 total_closure_equations=total_equations,seconds=monotonic()-start,
                 manifest_sha256=sha256(raw).hexdigest(),residual_sha256=sha256(residual_raw).hexdigest(),
                 scope='Structural decomposition only. No algebraic dimension, finite-root, admissibility, or realization claim.')
    (args.out/'multi-summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps(summary),flush=True)

if __name__=='__main__': main()
