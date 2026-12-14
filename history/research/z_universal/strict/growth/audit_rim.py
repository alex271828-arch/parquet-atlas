"""Compare independently collected candidate lists and certified types."""
from audit_terminals import typed, read, boxes, links, check, HERE, key, reductions
import json
from collections import Counter
from seed_boundary import inventory, BASE


def compare(d):
    z=BASE/'terminal-growth'
    full=BASE/'growth'/('d9-complete' if d==9 else f'd{d}')
    ordinary=typed(full,f'types{d}.jsonl')
    terms={k for k,f in ordinary.items() if not next(reductions(f),None)}
    sources=[z/'charged'/('d9-complete' if d==9 else f'd{d}'),z/'rim'/f'd{d}']
    if (z/'balanced'/f'd{d}'/f'terminal-types{d}.jsonl').is_file():
        sources.append(z/'balanced'/f'd{d}')
    candidates=[]
    for p in sources:
        report=json.loads((p/'summary.json').read_text())
        check(report['terminal_only'] and report['angular_exhausted']==[d])
        check(typed(p,f'terminal-types{d}.jsonl').keys()==terms)
        candidates.append(typed(p,'positive.jsonl'))
    union={k:f for x in candidates for k,f in x.items()}
    delta=sorted(k for k in union if not all(k in x for x in candidates))
    exclusions=boxes([links(union[k]) for k in delta]) if delta else []
    check(len(exclusions)==len(delta))
    check(all(int(x[1])==1 for x in exclusions))
    return dict(d=d,strict=len(ordinary),terminal=len(terms),positive=[len(x) for x in candidates],
                differences=len(delta),interval_rejected=len(exclusions),
                sources=[str(p.relative_to(z)) for p in sources])


if __name__=='__main__':
    report=[compare(d) for d in (9,10)]
    print(report)
    (BASE/'terminal-growth/rim/checked.json').write_text(json.dumps(report,indent=2)+'\n')
