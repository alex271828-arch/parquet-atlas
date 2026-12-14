"""Optional post-hoc comparison of two terminal runs and completed full strata."""
from collections import Counter
from pathlib import Path
import json
from certify import HERE, links, check
from finish_mixed import boxes
from propagation import variables, signed_nullity, signature
from reduce_maps import key, reductions


def read(folder, name):
    return [json.loads(line) for line in (folder/name).read_text().splitlines()]


def typed(folder, name):
    data=read(folder,name)
    index={key(r['faces']):r['faces'] for r in data}
    check(len(index)==len(data))
    return index


def control(base,d):
    folder=base/'growth' if d==12 else base/'growth'/f'd{d}'
    full=typed(folder,f'types{d}.jsonl')
    terminal={k for k,fs in full.items() if not next(reductions(fs),None)}
    eligible={k for k,fs in full.items() if signature(fs)=='RRTTZZ' or
              signed_nullity(*variables(fs))<=(0 if "P" in signature(fs) else 1)}
    sets=[]
    for out in ([base/'terminal-growth'] + ([base/'terminal-growth/charged'] if d!=12 else [])):
        run=out/f'd{d}'
        summary=json.loads((run/'summary.json').read_text())
        check(summary['terminal_only'] and summary['angular_exhausted']==[d])
        pos=typed(run,'positive.jsonl')
        types=typed(run,f'terminal-types{d}.jsonl')
        check(terminal==types.keys())
        check(eligible==full.keys() & pos.keys())
        sets.append(pos)
    different={}
    if len(sets)>1:
        a,b=sets
        different={k:(a[k] if k in a else b[k]) for k in sorted(a.keys()^b.keys())}
        if different:
            results=boxes([links(fs) for fs in different.values()])
            check(len(results)==len(different) and all(int(r[1])==1 for r in results))
    return dict(d=d,full=len(full),retained_realizations=len(eligible),
                terminal_types=len(terminal),confirmed_terminal_codes=sorted(terminal),
                positive_lists=[len(p) for p in sets],symmetric_difference_interval_excluded=len(different))


if __name__=='__main__':
    base=HERE.parents[3]/'output/z-universal/strict'
    reports=[control(base,d) for d in (12,11,10)]
    print(reports)
    (base/'terminal-growth/control.json').write_text(json.dumps(reports,indent=2)+'\n')
