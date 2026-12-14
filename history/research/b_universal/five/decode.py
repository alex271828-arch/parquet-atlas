"""Unroot worker maps, including reflection, with no use of a target list."""
from pathlib import Path
import json,gzip,sys,argparse
from multiprocessing import get_context
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from census import dump_maps
from from_z import map_code

def decode(line):
    out=[]
    for f in line.split()[1:]:
        pts,k=zip(*(q.split('/') for q in f.split(',')))
        out.append((tuple(map(int,pts)),tuple(int(words[int(j)][0]) for j in k)))
    return map_code(out,None)

def read(inputs):
    for path in inputs:
        with (gzip.open if path.suffix=='.gz' else open)(path,'rt') as f:
            yield from f

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('menu',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('inputs',type=Path,nargs='+')
    p.add_argument('--workers',type=int,default=5)
    args=p.parse_args()
    words=json.loads(args.menu.read_text())[0]
    with get_context('fork').Pool(args.workers) as pool:
        maps=list(pool.imap_unordered(decode,read(args.inputs),chunksize=30))
    print(len(maps),'raw',len(set(maps)),'unrooted')
    dump_maps(args.out,set(maps))

