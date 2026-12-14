"""Compare computed parent-child pairs to recorded elementary contractions."""
from matching import BASE, controls, key, check
import json


def read(path):
    return map(json.loads,path.read_text().splitlines())


if __name__=='__main__':
    folder=BASE/'terminal-growth/openings'
    starts={name:key(f) for name,f in controls()}
    known=set(starts.values())
    got={(starts[row['source']],key(row['faces'])) for row in read(folder/'matching-types.jsonl')}
    family=list(read(BASE/'reductions/elementary-steps.jsonl'))
    expected={(row['parent'],row['child']) for row in family if row['parent'] in known and
              all(len(group['vertices'])==2 for group in row['local'])}
    report=dict(computed_pairs=len(got), archived_pairs=len(expected), missing=len(expected-got),
                extra=len(got-expected), other_pairs=len({(r['parent'],r['child']) for r in family
                if r['parent'] in known}-expected))
    print(report)
    check(got==expected)
    fan={(starts[row['source']],key(row['faces'])) for row in read(folder/'fan-types.jsonl')}
    all_known={(r['parent'],r['child']) for r in family if r['parent'] in known}
    print('Expanded',len(fan),len(all_known),len(all_known-fan),len(fan-all_known))
    check(fan==all_known and got<=fan)
    report.update(fan_pairs=len(fan),known_parent_pairs=len(all_known),
                  fan_missing=len(all_known-fan),fan_extra=len(fan-all_known))
    (folder/'matching-audit.json').write_text(json.dumps(report,indent=2)+'\n')
