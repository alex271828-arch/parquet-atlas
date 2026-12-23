"""Race a structurally diverse selection of construction orders against the fair catalogue."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
from time import monotonic
from types import SimpleNamespace
from flint import ctx

from canonical import canonicalize
from compile import library
from priority import seed, partner

spec=importlib.util.spec_from_file_location('proof_disk',Path(__file__).with_name('search.py'))
native=importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)


def save(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)


def run(source,out,workers):
    fs,_,_=canonicalize(json.loads(source.read_bytes())['faces']);out.mkdir(exist_ok=True,parents=True)
    lib,_=library(out/'native');chosen=out/'nomination.json'
    def result(complete,reason,evidence,**extra):
        save(out/'result.json',dict(complete=complete,realizations=[],route='separator-ranked hinge equations',
             reason=reason,evidence=evidence,**extra))
    if len(set().union(*fs))>64:
        result(False,'Native chart size limit; exact folds remain available.',[])
        return
    from nomination import nominate
    record=nominate(source,out,fs,lib,workers,native.screen)
    options=list(record['proposals'])
    if not options:
        result(False,'No ranked two-hinge construction; other families continue.',['nomination.json'])
        return
    cursor=out/'allocation.json'
    allocation=json.loads(cursor.read_bytes()) if cursor.exists() else dict(index=0,retired=[],visits={},switches=[])
    from checkpoint_compatibility import conditioning_identity as implementation_identity
    implementation=implementation_identity()
    policy=native.fallback_identity()
    if allocation.get('fallback_policy')!=policy:
        from fallback_policy import recheck_start
        index=recheck_start([out/('chart' if i==0 else f'chart-{i}')/'run.json' for i in range(len(options))],allocation['index'])
        allocation.setdefault('fallback_revivals',[]).append(dict(
            previous_retired=list(allocation['retired']),previous_index=allocation['index'],recheck_index=index,policy=policy))
        # Retained native-limit charts deserve one same-depth pass under new
        # necessary predicates/fallbacks; no coordinate domain is restarted.
        allocation.update(index=index,retired=[],fallback_policy=policy)
    held_methods=allocation.setdefault('conditioning_holds',{})
    for index,method in list(held_methods.items()):
        if method!=implementation:
            if int(index) in allocation['retired']:allocation['retired'].remove(int(index))
            del held_methods[index]
    while len(allocation['retired'])<len(options):
        i=allocation['index']%len(options)
        if i in allocation['retired']:
            allocation['index']+=1;continue
        name=options[i];chart_name='chart' if i==0 else f'chart-{i}'
        chart=out/chart_name
        quota=min(90,36*(allocation['visits'].get(name,0)+1))
        args=SimpleNamespace(input=source,out=chart,workers=workers,canonical_order=True,
                             candidate=out/name,companion_picker=partner,shared_native=out/'native',
                             seconds=quota,depth=28,max_rows=175000,resume=(chart/'run.json').is_file())
        native.search(args,wider=True)
        r=json.loads((chart/'run.json').read_bytes());h=r['history'][-1]
        allocation['visits'][name]=allocation['visits'].get(name,0)+1
        if r['global_search_complete']:
            if h['cells'] or h.get('untested_children'):raise ArithmeticError('Incomplete focus cover')
            save(cursor,allocation)
            result(True,'Complete necessary construction excluded',
                   ['nomination.json','allocation.json',name,chart_name+'/run.json',chart_name+'/equations.json',
                    *[chart_name+'/'+x for x in r['companion_receipts']],chart_name+'/'+r['frontier']],pending=0)
            from patch_patterns import remember
            remember(json.loads((out/name).read_text()))
            return
        full=[z for z in r['history'] if not z.get('untested_children')]
        b=native.strong_growth(full)
        held=native.retained_hold(chart,record['input_sha256']) is not None
        saturated=held or (not h.get('untested_children') and (h['depth']>=28 or h['cells']>args.max_rows))
        # A weak early height pass can appear flat and then contract sharply.
        # Never demote midway through an incomplete level or across regimes.
        stalled=(not h.get('untested_children') and b is not None and b>=.9 and
                 allocation['visits'][name]>=2)
        if held:held_methods[str(i)]=implementation
        if saturated:allocation['retired'].append(i)
        if saturated or stalled:
            allocation['switches'].append(dict(chart=name,depth=h['depth'],branching=b,
                                                reason='conditioning hold' if held else 'native limit' if saturated else 'frontier stopped contracting'))
            allocation['index']+=1
        save(cursor,allocation)
        result(False,'Full-domain trial checkpointed',['nomination.json','allocation.json',name,chart_name+'/run.json'],
               candidate=name,depth=h['depth'],remaining=h['cells'],branching=b)
    result(False,'Finalists reached native limits or unresolved pivots; the independent catalogue and exact lanes continue.',
           ['nomination.json','allocation.json'])


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--workers',type=int,default=1)
    a=ap.parse_args();run(a.input,a.out,a.workers)
