"""Test the rank obstruction on positive candidates before geometric rejection."""
from collections import Counter
import json
from certify import HERE, check
from propagation import variables, signed_nullity, compress
from reduce_maps import edges, key, zero_sets, signature


def run(base):
    report = []
    for d in (12,11,10,9):
        folder = base if d == 12 else base / f'd{d}'
        partial = d == 9
        inp = 'partial.jsonl' if partial else 'positive.jsonl'
        answers = ('partial-' if partial else '') + f'verdicts{d}.jsonl'
        rows = [j['faces'] for j in map(json.loads, (folder/inp).read_text().splitlines()) if j['d']==d]
        verdicts = list(map(json.loads, (folder/answers).read_text().splitlines()))
        check(len(rows)==len(verdicts))
        kept, rejected = Counter(), Counter()
        for i,(fs,v) in enumerate(zip(rows,verdicts),1):
            check(i == v['line'] and key(fs)==v['map_code'])
            c,z,p = variables(fs)
            n = signed_nullity(c,z,p)
            # Use the signature only to retain a possible exception.
            reject = n > (0 if p else 1) and signature(fs)!='RRTTZZ'
            (rejected if reject else kept)[v['status']] += 1

            # Independent check of the minimal binary zero sets.
            bits, sinks, sizes = compress(c,z,p)
            minimal = {frozenset(e for e,j in c.items() if bits[j]==s) for s in sinks}
            old = [frozenset(mask) for mask in zero_sets(fs)]
            old.append(frozenset(c))
            check(minimal=={m for m in old if not any(t<m for t in old)})
        entry = dict(d=d, partial=partial, candidates=len(rows), rank_excludes_terminality=rejected,
                     retained=kept)
        print(entry)
        report.append(entry)
    (base/'rank-controls.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__ == '__main__':
    run(HERE.parents[3]/'output/z-universal/strict/growth')
