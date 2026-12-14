"""Pass Z from the five words, with the independent no-Z classification at the boundary.

The run command requires a fresh work directory. No previously known Z maps
are used. The separate compare step is deliberately absent from this script.
"""
import argparse,sys,subprocess,json,os
from pathlib import Path
from collections import Counter,defaultdict
from time import monotonic
from early import G,Q
import census,plain,bulk,folds
from saturate import key,rows,as_jsonl,inventory,tag,check,edges,quotient,proper,links,direct_length_test,minimal
from cone.criterion import classify
from seed_small import generate

def branch(work,out,workers):
    for name,mode,lo,hi in [('high','r',10,12),('equal','r',0,0),('low','r',1,2),('without-r','z',0,12)]:
        directory=work/name
        plain.build(directory,mode=='z',hi,work/'shared')
        census.execute(directory,workers,lo,hi)
        bulk.census(directory,out/'bulk'/name,mode,lo,hi,workers)
        folds.run(out/'bulk'/name,workers,False)

def merge(out,replay=False):
    found={}
    counts=Counter()
    for name in ['high','equal','low','without-r','residual']:
        path=out/'derived.jsonl' if name=='residual' else out/'bulk'/name/'cores.jsonl'
        for row in rows(path):
            f=row['faces']
            _,d,p,u,_=inventory(f)
            check(d==row['d'] and any(len(w)==4 and w[0]!=w[2] for v,w in f))
            want='without-r' if not any(w==[4]*4 for v,w in f) else (
                 'high' if d>=10 else 'residual' if d>=3 else 'low' if d else 'equal')
            check(name==want)
            proof=classify(f)
            check(proof!='reducible')
            k=key(f)
            check(k not in found)
            found[k]=dict(d=d,p=p,u=u,proof=proof,faces=f)
            counts[proof]+=1
    text=as_jsonl(sorted(found.values(),key=lambda r:(r['d'],key(r['faces']))))
    dest=out/'cores.jsonl'
    if replay:check(text==dest.read_text())
    else:dest.write_text(text)
    print('Sources',len(found),counts,flush=True)
    return dest

def opening(work,out,workers,table):
    generate(out/'boundary',False)
    subprocess.run([sys.executable,Q/'open_all.py',out/'generation','--work',work/'openings','--workers',str(workers),
                    '--table',table,'--boundary',out/'boundary/no-z.jsonl','--inputs',out/'cores.jsonl'],check=True)

def audit(out,workers):
    from fastphase import phase
    phase.install()
    start=monotonic()
    folder=out/'generation'
    boundary=rows(out/'boundary/no-z.jsonl')
    sources=rows(out/'cores.jsonl')
    known={tag(r['faces']):r['faces'] for r in boundary+sources}
    check(len(known)==len(boundary)+len(sources))
    parents=rows(folder/'parents.jsonl')
    proposed={r['parent']:set(r['proposals']) for r in parents}
    check(len(proposed)==len(parents) and all(r['complete'] for r in parents))
    s=json.loads((folder/'summary.json').read_text())
    check(not s['unfinished'])
    earlier=set(known)
    copies=Counter()
    front=set(known)
    for i,step in enumerate(s['steps']):
        need=set().union(*(proposed[k] for k in front))-earlier
        check(step['parents']==len(front) and step['pending']==len(need) and not step['unfinished'])
        if not need:break
        w=folder/f'wave{i}'
        folds.run(w,workers,True)
        jobs=rows(w/'pending.jsonl')
        check(len(jobs)==len(need))
        for r in jobs:
            f=r['faces']; k=r['parent']; z=set(map(tuple,r['zero']))
            digest=tag(f)
            check(k in front and digest in proposed[k] and digest in need and z and proper(f))
            need.remove(digest)
            check(inventory(f)[1]==r['d'])
            check(not any(z.intersection(edges(v)) for v,a in f if len(v)==5))
            check(direct_length_test(f,z) and minimal(f,z) and tag(quotient(f,z))==k)
            earlier.add(digest)
        check(not need)
        front=set()
        for r in rows(w/'cores.jsonl'):
            f=r['faces']; k=tag(f)
            check(k not in known)
            front.add(k)
            known[k]=f
            import networkx as nx
            graph=nx.Graph()
            graph.add_edges_from(r['zero'])
            copies[max(map(len,nx.connected_components(graph)))]+=1
        check(len(front)==step['new'])
    check(set(proposed)==set(known) and len(known)==s['parents'])
    check(not set().union(*proposed.values())-earlier)
    for r in boundary:del known[tag(r['faces'])]
    types=rows(folder/'types.jsonl')
    check(len(known)==len(types)==s['types'] and {key(f) for f in known.values()}=={key(r['faces']) for r in types})
    report=dict(outside=len(boundary),cores=len(sources),types=len(known),parents=len(parents),
        openings=len(known)-len(sources),largest_local_split=dict(sorted(copies.items())),
        by_d=dict(sorted(Counter(inventory(f)[1] for f in known.values()).items())),
        sources_by_d=dict(sorted(Counter(r['d'] for r in sources).items())),seconds=monotonic()-start)
    (out/'replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)

def run(a):
    out,work,n=a.output.resolve(),a.work.resolve(),a.workers
    if a.action=='run':
        check(not work.exists() and not out.exists())
        out.mkdir(parents=True)
        census.grow(work,out,n)
        census.extracted(out,n,False)
        branch(work,out,n)
    if a.action=='verify':
        generate(out/'boundary',True)
        census.extracted(out,n,True)
        for name in ('high','equal','low','without-r'):folds.run(out/'bulk'/name,n,True)
    if a.action in ('run','merge','verify'):merge(out,a.action=='verify')
    if a.action in ('run','open'):opening(work,out,n,a.table or work/'shared')
    if a.action in ('run','audit','verify'):
        audit(out,n)
        from inverses import run as inverse_audit
        inverse_audit(out,n)
        from ancestry import audit as ancestry_audit
        ancestry_audit(out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['run','merge','open','verify','audit'])
    p.add_argument('output',type=Path)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--table',type=Path)
    p.add_argument('--workers',type=int,default=8)
    run(p.parse_args())
