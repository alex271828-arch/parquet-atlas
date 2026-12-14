"""Regenerate the opening relation using full map codes as keys.

The saved digests only give names to rows. Missing codes, two different
codes with the same name, or a difference in any row cause failure.
No cached expansions are used.
"""
import argparse
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic
import open_all as op
from saturate import key, tag, rows, check

def compare(item):
    code, f = item
    r = op.children((code, f, 0), identify=key)
    check(r['complete'] and r['parent']==code)
    check(set(r['next']) == expected[code])
    return len(r['next']), r['counts']['elementary']

def run(out, table, workers):
    global expected
    start = monotonic()
    gen = out/'generation'
    names = {}
    def register(f):
        k, name = key(f), tag(f)
        check(names.setdefault(name, k)==k)
        return k
    parents = {}
    for path in (out/'boundary/no-z.jsonl',gen/'types.jsonl'):
        for row in rows(path):
            f = row['faces']
            k = register(f)
            check(k not in parents)
            parents[k] = f
    for path in sorted(gen.glob('wave*/pending.jsonl')):
        for row in rows(path):
            register(row['faces'])
    expected = {}
    for row in rows(gen/'parents.jsonl'):
        k = names[row['parent']]
        check(k not in expected and row['complete'])
        expected[k] = {names[t] for t in row['proposals']}
    check(set(expected)==set(parents))
    check(set(names.values())==set(parents).union(*expected.values()))
    op.phase.install()
    op.allowed = op.allowed_from_table(table)
    op.table = op.face_tables(op.allowed)
    tasks = sorted(parents.items(), key=lambda item:len(item[1]))
    pairs = proposals = 0
    with mp.get_context('fork').Pool(workers) as pool:
        for i,(n,m) in enumerate(pool.imap_unordered(compare,tasks),1):
            pairs += n
            proposals += m
            if i%500==0:
                print(i,len(tasks),round(monotonic()-start,2),flush=True)
    report = dict(parents=len(tasks),distinct_codes=len(names),distinct_pairs_including_rejections=pairs,
                  elementary_occurrences=proposals,seconds=monotonic()-start)
    print(report,flush=True)
    (out/'full-keys.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    cli.add_argument('--table',type=Path,required=True)
    cli.add_argument('--workers',type=int,default=8)
    a=cli.parse_args()
    run(a.output,a.table,a.workers)
