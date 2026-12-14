"""Export canonical ordinary cores of the finite single-quad and all higher-degree branches."""
from collections import Counter
from functools import lru_cache
import gzip
import json
import os
from pathlib import Path
import tempfile

from parquet_pass_b_single_finite import run as finite
from parquet_pass_b_multi_cores import run as higher
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import DATA,encode_code,fingerprint


def run():
    out=DATA/'parquet-pass-b-union'
    high=json.loads((out/'multi-cores.json').read_bytes())['degree_marks_per_core']
    small=json.loads((out/'core-example.json').read_bytes())['observed_members_per_core']
    expected=high.keys()|small.keys()
    codes={}
    def add(uid,raw):
        code=encode_code(raw)
        assert fingerprint(code)==uid
        if uid in expected:assert codes.setdefault(uid,code)==code
    paths=sorted(DATA.glob('parquet-sixty-*-completion/**/core-modes.json'))
    paths.extend(sorted(DATA.glob('parquet-sixty-43334-completion/belt-*-core-modes.json')))
    paths.extend([DATA/'parquet-sixty-53333-ico'/'modes.json',DATA/'parquet-sixty-53344'/'parents'/'modes.json',
                  DATA/'parquet-sixty-54444'/'ico-census.json'])
    for p in paths:
        d=json.loads(p.read_bytes())
        for uid,r in d.get('cores',d.get('families',{})).items():
            add(uid,r.get('canonical_darts',r.get('code')))
    higher(add)
    def observer(uid,code,*args):
        core,n=contract(code)
        add(fingerprint(core),core)
    finite(observer)
    for pattern,field in [('53344','direct_types'),('54334','maps'),('54344','maps')]:
        base=DATA/f'parquet-sixty-{pattern}'
        d=json.loads((base/'classification.json').read_bytes())
        @lru_cache(maxsize=2)
        def layer(b,j):
            return json.loads((base/f'direct/belt-{b:03d}/layer-{j:05d}.json').read_bytes())['maps']
        for uid,r in sorted(d[field].items(),key=lambda q:q[1]['placements'][0]):
            cid=r['core']
            if cid in codes:continue
            b,j=r['placements'][0]
            r=layer(b,j)[uid]
            code=encode_code(r['code'])
            assert fingerprint(code)==uid and r['metric']['status']=='realized'
            core,n=contract(code)
            add(cid,core)
    assert expected==codes.keys(),sorted(expected-codes.keys())[:10]
    dst=out/'higher-finite-core-darts.jsonl.gz'
    with tempfile.NamedTemporaryFile(dir=out,delete=False) as tmp:
        with gzip.GzipFile(fileobj=tmp,mode='wb',mtime=0,filename='') as g:
            for uid,code in sorted(codes.items()):g.write(json.dumps([uid,code],separators=(',',':')).encode()+b'\n')
    os.replace(tmp.name,dst)
    with gzip.open(dst,'rt') as g:
        verified={uid:encode_code(code) for uid,code in map(json.loads,g)}
    assert verified==codes
    print(len(codes),dst)

if __name__=='__main__':run()
