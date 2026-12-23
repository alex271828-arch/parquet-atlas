"""One-parameter necessary covers with safe finite tails.

The planner only identifies equations left for algebraic closure. Such equations
may vanish identically; their presence never establishes a finite root set.
A failed search leaves the original domain open, without a dimension claim.
"""
from itertools import combinations
from hashlib import sha256
from pathlib import Path
from time import monotonic
from collections import Counter
import argparse
import json
import structural


def pairs(vertices):
    return {tuple(sorted(pair)) for pair in combinations(vertices,2)}


def closures(faces, data, seed, parameter, tail):
    """List not-yet-imposed input chord equations at each construction stage."""
    req=set(data['metric']); known=set(seed['reached']); used=req & pairs(known)
    added=set(parameter['added']); known.update(added)
    if parameter['kind']=='circle':
        used.update(tuple(sorted((parameter['vertex'],a))) for a in parameter['anchors'])
    else:
        used.update(req & pairs(faces[parameter['face']]))
    result=[]
    def collect(stage):
        available=sorted((req & pairs(known))-used)
        if available:
            result.append(dict(stage=stage,known=sorted(known),equations=[dict(pair=list(pair),squared_chord=data['metric'][pair]) for pair in available]))
            used.update(available)
    collect(0)
    for stage, step in enumerate(tail,1):
        if step['kind']=='sphere':
            v=step['vertex']; known.add(v)
            used.update(tuple(sorted((v,a))) for a in step['anchors'])
        else:
            child=step.get('child',step.get('face')); known.update(faces[child])
            used.update(req & pairs(faces[child]))
            if step['kind']=='hinge':
                # The corner equations used to fix the third edge vector are
                # also construction equations, not independent closures.
                v=step['vertex']; neighbors=set()
                for face in faces:
                    if v in face:
                        i=face.index(v); neighbors.update((face[i-1],face[(i+1)%len(face)]))
                used.update(req & pairs((neighbors|{v})&known))
        collect(stage)
    return result


def candidates(faces,seed,data):
    known=set(seed['reached']); allv=set(data['vertices']); seen=set()
    for v in sorted(allv-known):
        anchors=sorted(known&data['chords'][v])
        for a,b in combinations(anchors,2):
            yield dict(kind='circle',vertex=v,anchors=[a,b],added=[v])
    for fi,face in enumerate(faces):
        shared=set(face)&known
        if len(shared)!=2: continue
        for a,b in zip(face,face[1:]+face[:1]):
            if {a,b}!=shared: continue
            key=(fi,tuple(sorted((a,b))))
            if key in seen: continue
            seen.add(key)
            yield dict(kind='hinged_face',face=fi,anchors=[a,b],added=sorted(set(face)-known))


def plan(faces, seed=None):
    start=monotonic()
    seed=structural.plan(faces) if seed is None else seed
    if seed['complete']:
        return dict(route='finite',seed=seed,candidate_count=0,seconds=monotonic()-start)
    data=structural.prepare(faces); ranked=[]; count=0
    for parameter in candidates(faces,seed,data):
        count+=1
        tail=structural.from_base(faces,seed['base_face'],data,initial_known=set(seed['reached'])|set(parameter['added']))
        equations=closures(faces,data,seed,parameter,tail['steps'])
        cost=(not bool(equations),not tail['complete'],len(tail['unresolved_vertices']),equations[0]['stage'] if equations else 10**9,tail['binary_steps'],str(parameter))
        ranked.append((cost,dict(parameter=parameter,tail=tail,closures=equations)))
    ranked.sort(key=lambda item:item[0])
    best=ranked[0][1] if ranked else None
    return dict(route='one_parameter_closure_candidate' if best and best['closures'] else 'no_closure_found',
                seed=seed,best=best,candidate_count=count,
                with_closure=sum(bool(item['closures']) for _,item in ranked),
                full_tails_with_closure=sum(bool(item['closures']) and item['tail']['complete'] for _,item in ranked),
                seconds=monotonic()-start,
                scope='Necessary parameter cover only. Closure equations may be identically zero; singular roots and parameter degeneracies require exact resolution. Failure is not a dimension or absence proof.')


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--catalogue',type=Path,required=True); parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    raw=(args.catalogue/'manifest.json').read_bytes(); manifest=json.loads(raw); counts=Counter(); start=monotonic(); full=0; unresolved=[]
    with (args.out/'closure-plans.jsonl').open('w') as out:
        for i,entry in enumerate(manifest['entries'],1):
            blob=(args.catalogue/entry['input']).read_bytes()
            if sha256(blob).hexdigest()!=entry['input_sha256']: raise ValueError('Input identity changed')
            result=plan(json.loads(blob)['faces']); result.update(alias=entry['alias'],case=entry['case'],source_sha256=entry['input_sha256'])
            out.write(json.dumps(result,separators=(',',':'))+'\n'); counts[result['route']]+=1
            if result.get('full_tails_with_closure',0): full+=1
            if result['route']=='no_closure_found': unresolved.append(entry['alias'])
            if i%500==0: out.flush(); print(json.dumps(dict(processed=i,routes=dict(counts),seconds=monotonic()-start)),flush=True)
    summary=dict(count=sum(counts.values()),routes=dict(counts),one_parameter_full_tail_candidates=full,no_closure_found=unresolved,seconds=monotonic()-start,manifest_sha256=sha256(raw).hexdigest(),scope='Structural planning only. One-parameter candidate is not a finite-root or realization completeness claim. No closure found does not prove more parameters are necessary.')
    (args.out/'closure-summary.json').write_text(json.dumps(summary,indent=2)+'\n'); print(json.dumps({k:v for k,v in summary.items() if k!='no_closure_found'}),flush=True)

if __name__=='__main__': main()
