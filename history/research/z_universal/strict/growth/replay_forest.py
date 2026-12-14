"""Check all recorded descents and reconstruct each child using the disk algorithm.

This is directed replay. The mask and the desired child come from the old
catalogue analysis. This program never generates a source list for a census.
"""
import argparse
from collections import Counter
import gzip
import json
from audit_mixed import ARCHIVE
from general_audit import inspect
from saturate import ROOT,allowed_from_table,tag,rows,check,quotient,key,inventory,edges


def run(table):
    if table:
        menu=allowed_from_table(table)
    else:
        from open_vertices import allowed_fans
        menu=allowed_fans()
    with gzip.open(ARCHIVE,'rt') as f:
        maps=json.load(f)['types']
    folder=ROOT/'benchmark'
    sources={tag(r['faces']) for r in rows(folder/'whole-sources.jsonl')}
    prior={tag(r['faces']):r['faces'] for r in rows(ROOT/'seeds/no-z.jsonl')}
    data=rows(folder/'forest.jsonl')
    check(set(maps)=={r['id'] for r in data} and len(maps)==len(data))
    check({r['key'] for r in data if 'parent' not in r}==sources)
    counts=Counter()
    for r in sorted(data,key=lambda r:r['vertices']):
        fs=maps[r['id']]['faces']
        check(tag(fs)==r['key'] and inventory(fs)[4]==r['vertices'])
        if 'parent' in r:
            parent=prior[r['parent']]
            z=set(map(tuple,r['zero']))
            check(z and all(not z.intersection(edges(v)) for v,w in fs if len(v)==5))
            size=inspect(fs,z,key(parent),key(fs),menu)
            check(2<=size==r['max_copies']<=6)
            counts[size]+=1
        prior[r['key']]=fs
    result=dict(scope='Directed replay of recorded maps',sources=len(sources),recovered=sum(counts.values()),
                types=len(maps),by_max_copies=sorted(counts.items()))
    (folder/'directed.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--table',type=Path)
    run(p.parse_args().table)
