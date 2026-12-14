"""Structural count on old maps. This is a stress test of the uniform rule only."""
from collections import Counter
from saturate import ROOT,BASE,as_jsonl,rows,tag,inventory,check
from propagation import inspect
from audit_mixed import ARCHIVE
import gzip,json

def run():
    starts=[]
    counts=Counter()
    pairs=Counter()
    with gzip.open(ARCHIVE,'rt') as f:
        maps=json.load(f)['types']
    for row in maps.values():
        fs=row['faces']
        kind,d,p,u,v=inventory(fs)
        check(kind!='no_Z')
        r=inspect(fs,keep_p=True)
        counts[d,r['terminal']]+=1
        if r['terminal']:
            starts.append(dict(d=d,p=p,u=u,faces=fs))
            pairs[p,u]+=1
    print('sources',len(starts),sorted(counts.items()),flush=True)
    folder=ROOT/'benchmark'
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'whole-sources.jsonl').write_text(as_jsonl(starts))
    (folder/'whole-count.json').write_text(json.dumps(dict(scope='Structural count on recorded Z maps',starts=len(starts),
     rows=[dict(d=d,sources=counts[d,True],others=counts[d,False]) for d in range(13)],
     pairs=[dict(p=p,u=u,sources=v) for (p,u),v in sorted(pairs.items())]),indent=2)+'\n')
if __name__=='__main__':run()
