"""Maximal ordinary cores of the entire Q9 catalogue, with a direct inverse check.

For the Q9/Q27 intersection the Q27 metric ledger already counts orbits on
each core. Contract and canonically encode every remaining Q9 type. Reopen
the contracted edges and check equality to the input using the shared project
contraction implementation.
"""
import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from parquet_pass_b_q9_marks import SRC, get, db, read_marks, digest
from parquet_pass_b_single_q27 import ARCHIVE, OUT, core_codes
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import atomic_json, encode_code, fingerprint, worker_pool


@cache
def connection(path):
    return db(path)


def measure(uid,raw,found,codes):
    code=encode_code(raw)
    assert fingerprint(code)==uid
    marks=read_marks(code)[0]
    assert marks&256 and not marks&(1<<26)
    core,k=contract(code)
    key=fingerprint(core)
    assert codes.setdefault(key,core)==core
    assert (key==uid)==(k==0)
    found[uid]=(key,k)


def batch(job):
    paths,keys=job
    pending=set(keys)
    found={};codes={}
    for p in paths:
        if not pending:break
        rows=connection(p).execute('SELECT key,input FROM tasks WHERE key IN ('+','.join('?' for _ in pending)+')',
            sorted('m:'+h for h in pending))
        for key,blob in rows:
            if blob is None:continue
            uid=key[2:];pending.remove(uid)
            measure(uid,json.loads(gzip.decompress(blob)),found,codes)
    return found,codes


def write_codes(path,codes):
    with NamedTemporaryFile(dir=path.parent,delete=False) as tmp:
        name=Path(tmp.name)
        try:
            with gzip.GzipFile(fileobj=tmp,filename='',mode='wb',mtime=0) as compressed:
                compressed.write(json.dumps(dict(sorted(codes.items())),separators=(',',':')).encode())
            tmp.flush()
            os.fsync(tmp.fileno())
        except BaseException:
            name.unlink(missing_ok=True)
            raise
    try:
        with gzip.open(name,'rb') as compressed:
            exported=json.load(compressed)
        assert len(exported)==len(codes)
        for key,code in exported.items():assert encode_code(code)==codes[key]
        name.replace(path)
    finally:
        name.unlink(missing_ok=True)


def main(paths,prior,jobs):
    final=get(SRC/'b9-final/octagonal-caps/final-verdict.json')
    base=get(SRC/'b9-layer7-and-octagon.json')
    valid=set(get(SRC/'b9-final/summary.json.gz')['realized_codes'])
    old=set(base['layer_7']['codes'])|set(base['shared_octagonal_rim']['codes'])
    valid.update(old|set(final['new_to_q9_ids']))
    assert len(valid)==final['final_unmarked_pp']
    check=sha256()
    qpath=SRC/'q27-bulk/q9-q27-ids.gz'
    excluded=0
    with gzip.open(qpath,'rb') as f:
        for line in f:
            check.update(line)
            valid.remove(line.rstrip().decode('ascii'))
            excluded+=1
    q27proof=get(SRC/'q27-bulk/q9-q27.json')
    assert check.hexdigest()==q27proof['q9_q27_digest'] and excluded==q27proof['q9_with_q27']
    selection_hash=digest({bytes.fromhex(h) for h in valid})
    found={};codes={}
    for uid,r in get(prior).items():
        if uid in valid:measure(uid,r['unmarked_code'],found,codes)
    needed=set(final['new_to_q9_ids'])&valid
    for f in sorted((SRC/'b9-final/octagonal-caps/anchored/shards').glob('*.json.gz')):
        for uid,r in get(f)['maps'].items():
            if uid in needed:
                measure(uid,r['unmarked_code'],found,codes)
                needed.remove(uid)
    assert not needed
    keys=sorted(valid-found.keys());print('Reading and contracting',len(keys),'Q9 codes, supplemented by',len(found),flush=True)
    with worker_pool(jobs) as pool:
        for part,part_codes in pool.map(batch,[(paths,keys[i:i+190]) for i in range(0,len(keys),190)]):
            assert not part.keys()&found.keys()
            found.update(part)
            for key,code in part_codes.items():assert codes.setdefault(key,code)==code
    assert valid==found.keys()
    unique=Counter(row[0] for row in found.values())
    desc=Counter(row[1] for row in found.values())
    q=OUT/'q27-marks.json'
    data=get(q)['cores']
    common=Counter({key:sum(v for k,v in r['incidence'].items() if 'Q9' in k.split('+')) for key,r in data.items()})
    common+=Counter()
    assert common.total()==excluded
    combined=common+unique
    assert combined.total()==final['final_unmarked_pp']
    q27keys={key for key,r in data.items() if r['types']}
    for key,code in core_codes(get(ARCHIVE/'classification.json')).items():
        if key in q27keys:assert codes.setdefault(key,code)==code
    assert set(codes)==set(combined)|q27keys
    result=dict(scope='All Q9 types with one row per maximal ordinary-edge core. Q9-only column means outside Q27.',
                q27_membership_sha256=check.hexdigest(),outside_q27_membership_sha256=selection_hash,
                q27_core_certificate_sha256=sha256(q.read_bytes()).hexdigest(),
                positive_types=combined.total(),cores=len(combined),cores_carrying_both_marks_on_one_type=len(common),
                outside_q27_types=len(found),cores_of_those_types=len(unique),
                core_ids_absent_from_complete_q27=len(set(combined)-q27keys),
                core_ids_shared_with_complete_q27=len(set(combined)&q27keys),
                contractions_per_type_outside_q27=dict(sorted(desc.items())),
                by_core={k:dict(Q9_and_Q27=common[k],Q9_without_Q27=unique[k]) for k in sorted(combined)})
    atomic_json(OUT/'q9-cores.json',result)
    write_codes(OUT/'q9-q27-core-codes.json.gz',codes)
    print({k:v for k,v in result.items() if isinstance(v,int)},flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('databases',nargs='+',type=Path)
    cli.add_argument('--jobs',type=int,default=4)
    cli.add_argument('--prior',type=Path,default=Path.home()/'parquet-b9-sweep/output/parquet-sixty-single-quad/b9-batch-prior.json.gz')
    args=cli.parse_args()
    if not __debug__ or args.jobs<1:cli.error('Use enabled proof assertions and positive worker count')
    main(args.databases,args.prior,args.jobs)
