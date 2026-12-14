"""Combine prospective bases. Keep failures of recognition separate from exclusions."""
import angular as a
from angular_model import model
from pathlib import Path
from collections import Counter
from multiprocessing import get_context
import argparse

def test(b):
    if any(d[0]==6 for d in b):
        return 'mixed'
    try:
        candidate=model(a.CoreTopology(b))
        if candidate is None:return 'unresolved'
        return 'flat' if candidate[1] else 'strict'
    except (ValueError,AssertionError,ArithmeticError,StopIteration):
        return 'unresolved'

def select(out,folders,workers):
    inputs=sorted(set().union(*(a.load_maps(f/'bases.json.gz') for f in folders)))
    with get_context('fork').Pool(workers) as pool:
        labels=pool.map(test,inputs,chunksize=1)
    out.mkdir(exist_ok=True,parents=True)
    for fn,status in [('bases',{'strict','mixed'}),('unresolved',{'unresolved'})]:
        a.dump_maps(out/(fn+'.json.gz'),{b for b,s in zip(inputs,labels) if s in status})
    a.summary(out/'recognition.json',dict(input=len(inputs),faces=Counter(labels)))

if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('folders',nargs='+',type=Path)
    p.add_argument('--workers',type=int,default=6)
    args=p.parse_args()
    select(args.out,args.folders,args.workers)
