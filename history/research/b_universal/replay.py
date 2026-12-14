"""Check the final strict witnesses and rerun every interval rejection.

Use the sorted full tuples as identifiers. No algebraic recognition needed.
Recreate the initial candidates using census.py generate if desired.
"""
import argparse, gzip, json, os, shlex, subprocess, tempfile
from collections import Counter
from multiprocessing import get_context
from pathlib import Path
from census import CoreTopology, OUT, load_maps, phase
from certify_small import check_metric, fans_of
from length_test import GROWTH
from wheels import fingerprint

def verify(task):
    c,line=task
    digest,status,data=json.loads(line)
    assert digest==fingerprint(c)
    t=CoreTopology(c)
    fans,n=fans_of(t)
    if status=='strict':
        assert check_metric(t,data,fans,n)
    else:
        assert status=='excluded'
        raw=f'1 {len(fans)} {n}\n'+''.join(w+' '+' '.join(map(str,q))+'\n' for w,q in fans)
        r=subprocess.check_output([BIN],input=raw,text=True).split()
        assert len(r)==4 and r[:2]==['1','1'] and int(r[2])==data
    return status

def run(a):
    global BIN
    phase.install()
    with tempfile.TemporaryDirectory() as tmp:
        BIN=Path(tmp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-std=c++20','-O3',
             '-DZ_LINK_DEPTH=200',GROWTH/'link_boxes.cpp','-o',BIN],check=True)
        with get_context('fork').Pool(a.workers) as pool:
            for source,proofdir in [(a.out/'from-z',a.out/'from-z'),(a.out,a.out/'small')]:
                inputs=sorted(c for c in load_maps(source/'survivors.json.gz') if max(k for k,_,_ in c)<=6)
                with gzip.open(proofdir/'proofs.jsonl.gz','rt') as f:
                    results=list(pool.imap(verify,zip(inputs,f,strict=True),chunksize=24))
                yes={c for c,s in zip(inputs,results,strict=True) if s=='strict'}
                assert yes==load_maps(proofdir/'certified.json.gz')
                print(proofdir,Counter(results),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=4)
    if not __debug__:raise RuntimeError('enable assertions')
    run(parser.parse_args())
