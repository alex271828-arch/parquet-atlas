"""Extract a uniform sample without replacement from a stopped v1.5 run.

Open the run read-only and immutable. No supervisor is started. Rejection
sampling of holes in the job ID range gives each pending job equal weight.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import closing
import hashlib
import json
from pathlib import Path
import random
import sqlite3
import zlib


def draw(run, out, n, seed):
    source=run/'run.db'
    status=json.loads((run/'status.json').read_text())
    if (status['state']!='stopped' or status['version']!='parquet-queue-sweeper-1.5'
            or status['active'] or status['filter_active'] or (run/'run.db-wal').exists()):
        raise ValueError('expected an idle, checkpointed v1.5 source')
    if not 0<n<=status['queue_entries']:
        raise ValueError('invalid sample size')
    stamp=source.stat().st_mtime_ns
    rng=random.Random(seed)
    ids=set()
    phases=Counter()
    with closing(sqlite3.connect(source.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as con:
        con.execute('PRAGMA query_only = ON')
        identity,finished=con.execute('SELECT * FROM run_info').fetchone()
        stats=con.execute('SELECT nodes,candidates FROM run_stats').fetchone()
        if finished or stats!=(status['nodes'],status['candidates']):
            raise ValueError('incorrect source')
        lo=con.execute('SELECT min(id) FROM dq_jobs').fetchone()[0]
        hi=con.execute('SELECT max(id) FROM dq_jobs').fetchone()[0]
        with out.open('x') as f:
            while len(ids)<n:
                k=rng.randint(lo,hi)
                if k in ids: continue
                row=con.execute('SELECT phase,flags,source,offset,raw_size FROM dq_jobs WHERE id=?',(k,)).fetchone()
                if row is None: continue
                phase,flags,src,offset,size=row
                if phase not in (0,2) or flags not in range(4):
                    raise ValueError('invalid phase or flags')
                if src<0:
                    data=zlib.decompress(con.execute('SELECT payload FROM dq_blobs WHERE id=?',(k,)).fetchone()[0])
                else:
                    payload,length,crc=con.execute('SELECT payload,raw_size,raw_crc FROM migration_inputs WHERE id=?',(src,)).fetchone()
                    block=zlib.decompress(payload)
                    if len(block)!=length or zlib.crc32(block)!=crc%2**32:
                        raise ValueError('incorrect imported shard')
                    data=block[offset:offset+size]
                if len(data)!=size:raise ValueError('invalid record length')
                ids.add(k)
                phases[phase]+=1
                print(k,phase,flags&1,flags>>1,data.hex(),file=f)
    if source.stat().st_mtime_ns!=stamp:
        raise ValueError('source modified')
    summary=dict(identity=identity,population=status['queue_entries'],seed=seed,sample=len(ids),
                 phases=phases,sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    out.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('run',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--sample',type=int,default=4096)
    p.add_argument('--seed',type=int,default=155291)
    a=p.parse_args()
    draw(a.run,a.out,a.sample,a.seed)
