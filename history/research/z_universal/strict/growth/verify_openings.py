"""Replay the proof chain from boundary + specified sources before comparing to a catalogue."""
from collections import Counter
import argparse
from pathlib import Path
import json
from saturate import ROOT,BASE,rows,tag,inventory,proper,check,quotient,links,minimal,boxes,decide,key,edges


def verify(folder,inputs):
    report=json.loads((folder/'summary.json').read_text())
    seeds=rows(ROOT/'seeds'/report.get('boundary','screened.jsonl'))
    for path in inputs:
        seeds+=rows(path)
    depth={tag(r['faces']):0 for r in seeds}
    known={tag(r['faces']):r['faces'] for r in seeds if inventory(r['faces'])[0]=='residual'}
    check(len(depth)==len(seeds))
    proof=rows(folder/'proofs.jsonl')
    lines=boxes([links(r['faces']) for r in proof])
    check(len(lines)==len(proof))
    seen=set(depth)
    verdicts=Counter()
    for i,(r,line) in enumerate(zip(proof,lines),1):
        f=r['faces']
        digest=tag(f)
        check(digest not in seen and r['parent'] in depth)
        seen.add(digest)
        z=set(map(tuple,r['zero']))
        check(proper(f) and inventory(f)[:2]==('residual',r['d']))
        check(z and z<={e for vs,_ in f for e in edges(vs)})
        check(tag(quotient(f,z))==r['parent'] and minimal(f,z))
        if report.get('keep_p'):
            check(all(not(z & set(edges(vs))) for vs,w in f if len(vs)==5))
        status=r['decision']['status']
        verdicts[status]+=1
        if status=='undecided':continue
        decide((i,f,line,dict(r['decision'],line=i)))
        if status=='realized':
            known[digest]=f
            depth[digest]=depth[r['parent']]+1
    out=rows(folder/'types.jsonl')
    check(len(out)==len(known) and {tag(r['faces']) for r in out}==known.keys())
    check(all(inventory(r['faces'])[:2]==('residual',r['d']) for r in out))
    totals=Counter(r['d'] for r in out)
    s=json.loads((folder/'summary.json').read_text())
    check(s['seeds']==len(seeds) and s['decisions']==verdicts and s['residual_count']==len(out))
    check(s['by_d']=={str(k):v for k,v in totals.items()})
    return dict(seeds=len(seeds),verified=dict(verdicts),total=len(known),by_d=dict(sorted(totals.items())),
                generation=dict(sorted(Counter(depth[k] for k in known).items()))),known


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--inputs',type=Path,nargs='*',default=[ROOT/'rim/d9/terminal-types9.jsonl'])
    p.add_argument('--compare',action='store_true')
    a=p.parse_args()
    report,found=verify(a.folder,a.inputs)
    if a.compare:
        from audit_mixed import archived,ARCHIVE
        comparison={}
        for d in range(3,10):
            old=archived(ARCHIVE,d)
            own={key(f) for f in found.values() if inventory(f)[1]==d}
            comparison[d]=dict(common=len(old.keys() & own),unrecovered=len(old.keys()-own),extra=len(own-old.keys()))
        report['comparison']=comparison
    text=json.dumps(report,indent=2)+'\n'
    (a.folder/('comparison.json' if a.compare else 'verified.json')).write_text(text)
    print(text,end='')
