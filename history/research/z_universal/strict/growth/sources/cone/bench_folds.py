"""Single-process benchmark of the two exact witness caches, without a catalogue."""
from collections import Counter
import json
from pathlib import Path
import sys
from time import perf_counter

from star_cache import StarCache
from fold_cache import FoldCache, GROWTH
sys.path.insert(0,str(GROWTH/'sources'))
from collect import unpack
from run import direct_length_test
from finish12 import boxes
from certify import check,links


def sample(path,menu,hop,rectangle,limit):
    words,_,_=json.loads(menu.read_text())
    out=[]
    with path.open() as f:
        for i,line in enumerate(f):
            if i%hop:
                continue
            try:
                d,faces=unpack(line,words,0,rectangle,False)
                if d!=(2 if rectangle else 0):
                    continue
                pairs,fans=links(faces)
                check(len(fans)+len(faces)==len(pairs)+2)
            except (ValueError, ArithmeticError, IndexError, KeyError):
                if rectangle:
                    raise
                continue  # The no-rectangle file is a truncated timing sample.
            if direct_length_test(faces,set(pairs)):
                out.append((pairs,fans))
                if len(out)==limit:
                    break
    return out


def run(folder):
    small=sample(folder/'samplez',folder/'plain/z/menu.json',2,False,100)
    other=sample(folder/'low/r/unique',folder/'low/r/menu.json',413,True,100)
    data=small+other
    start=perf_counter()
    lines=boxes(data)
    check(len(lines)==len(data))
    print(len(small),len(other),'maps, intervals and compilation',perf_counter()-start,flush=True)
    reference=[]
    for cls in (FoldCache,StarCache):
        cache=cls()
        for j in range(2):
            t=perf_counter()
            results=[]
            for i,((pairs,fans),line) in enumerate(zip(data,lines),1):
                check(int(line[0])==i)
                result=cache.predict(fans,len(pairs)) if cls is StarCache else None
                if int(line[1]):
                    check(result is None)
                    results.append('interval')
                    continue
                if result is None:
                    result=cache.solve(fans,list(map(float,line[4:])))
                cert,flat=result
                results.append('flat' if flat else 'strict')
            if reference:
                check(reference==results)
            else:
                reference=results
            print(cls.__name__,j,perf_counter()-t,Counter(results),cache.count,flush=True)


if __name__=='__main__':
    run(Path(sys.argv[1]))
