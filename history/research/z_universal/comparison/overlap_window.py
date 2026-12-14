"""Full-depth control on the same contiguous block of roots in four searches.

This is a conditional timing, not a random sample of all roots. The block
4..34 is the first run of at least 30 consecutive completed roots between
two unfinished roots in the original p28 timing. Root ids start at zero.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import inventory_overlap as test
from scale_growth import tables, save
import shared_growth as growth


def run(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    groups = [(39,9,11,4,14),(39,9,9,4,15),(39,9,13,4,13)]
    jobs = [tables(g,out)[0] for g in groups]
    def signature(j):
        rows = growth.families(j)
        return ([r['fans'] for r in rows if r['roots']],
                sorted((r['fans'],r['edge_cells']) for r in rows))
    sig = signature(jobs[0])
    if len(sig[0])!=300 or any(signature(batch)!=sig for batch in jobs[1:]):
        raise ValueError('root order or fold masks changed')
    first, last = 4,34
    result = dict(groups=groups,first=first,last=last,collars=len(sig[1]),bins=128,grid=128,
                  signature_sha256=sha256(repr(sig).encode()).hexdigest(),runs={})
    for indices,name in [([0,1,2],'all'),([0],'x'),([1],'y'),([2],'z')]:
        batch, masks = [], []
        for i in indices:
            masks.append(((1<<len(jobs[i]))-1)<<len(batch))
            batch.extend(jobs[i])
        with TemporaryDirectory(dir=out) as sub:
            table, maps = Path(sub)/'table', Path(sub)/'maps'
            words, roots = growth.write_table(table,batch,128,128)
            if [r['fans'] for r in roots] != sig[0]:
                raise ValueError('root order changed')
            cmd = [args.worker.resolve(), table, str(first),str(last),'0',maps,'32',str(args.seconds)]
            p = subprocess.run(cmd, capture_output=True, text=True, check=True)
            row = json.loads(p.stderr)
            lines = [line.split() for line in p.stdout.splitlines()]
            if [int(r[0]) for r in lines] != list(range(first,last+1)) or row['frontier']:
                raise ValueError('wrong scope')
            if (any(int(r[5])!=roots[int(r[0])]['roots'] or bool(int(r[3]))==bool(int(r[6]))
                    for r in lines) or sum(int(r[1]) for r in lines)!=row['nodes']
                    or sum(not int(r[3]) for r in lines)!=row['open_roots']):
                raise ValueError('root totals disagree')
            row.update(test.summarize(row,masks,roots[first:last+1]))
            row['root_results'] = [[int(r[i]) for i in (0,1,2,3)] for r in lines]
            records = {}
            if growth.read_maps(maps,words,batch,records)!=row['closed']:
                raise ValueError('incorrect map count')
            row['codes'] = sorted(r['canonical_code'] for r in records.values())
            result['runs'][name] = row
            print(name,row['nodes'],row['wall_seconds'],row['open_roots'],len(records),flush=True)
    rows = result['runs']
    result['complete_block'] = all(r['open_roots']==0 for r in rows.values())
    if result['complete_block']:
        result['same_candidates'] = (set(rows['all']['codes']) ==
                                     set.union(*(set(rows[n]['codes']) for n in 'xyz')))
        for k in ('nodes','cpu_seconds','wall_seconds'):
            result[k] = dict(separate=sum(rows[n][k] for n in 'xyz'), together=rows['all'][k])
    save(out/'window.json',result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--worker',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=100)
    run(parser.parse_args())
