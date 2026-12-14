"""Partition a fixed face inventory by the multiplicities of unoriented vertex stars."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from time import monotonic
import json

from collars import CollarTable,star_key,LABEL,WORDS
from collar_inventory import vertex_type,role,face_type


def iter_star_profiles(tab):
    """Enumerate multiplicity vectors lazily, in canonical vertex-star order."""
    vals=sorted(tab.totals)
    def parts(w):
        return tuple(w.count(a) for a in vals)
    # The remaining angular defect after subtracting 12 degrees per pentagon
    # has a fixed total; process the most restrictive stars first.
    def excess(w):
        return (360-sum(w)-12*w.count(108))//30
    stars=sorted(set(map(star_key,tab.stars)),key=lambda w:(-excess(w),w))
    columns=[(1,excess(w),*parts(w)) for w in stars]
    cap=(tab.vertices,24-2*tab.inventory.get('P',0),*(tab.totals[a] for a in vals))
    def choices(i,rem):
        col=columns[i]
        for n in range(1+min(a//b for a,b in zip(rem,col) if b)):
            yield n,tuple(a-n*b for a,b in zip(rem,col))
    @lru_cache(maxsize=65536)
    def viable(i,rem):
        if not rem[0]:return not any(rem)
        if i==len(stars):return False
        return any(viable(i+1,left) for _,left in choices(i,rem))
    def visit(i,rem,ns):
        if not rem[0]:
            yield ns+[0]*(len(stars)-len(ns));return
        for n,left in choices(i,rem):
            if viable(i+1,left):yield from visit(i+1,left,ns+[n])
    def stream():
        try:
            yield from visit(0,cap,[])
        finally:
            viable.cache_clear()
    return [''.join(str(LABEL[a]) for a in w) for w in stars], stream()


def star_profiles(inventory):
    words,profiles=iter_star_profiles(CollarTable(inventory))
    return words,list(profiles)


def main():
    p=ArgumentParser(description=__doc__)
    for k in WORDS:p.add_argument('--'+k,type=int,default=0)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    inv={k:getattr(a,k) for k in WORDS if getattr(a,k)}
    words,profiles=star_profiles(inv)
    a.output.write_text(json.dumps(dict(inventory=inv,stars=words,profiles=profiles),separators=(',',':'))+'\n')
    print(len(profiles),flush=True)


if __name__=='__main__':main()
