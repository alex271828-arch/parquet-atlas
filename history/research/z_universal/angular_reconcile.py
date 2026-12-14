"""Reconcile the 52 unfinished ordered roots against three longer worker logs.

Generated earlier maps and descendant catalogues are never used as pruning
rules. A root is discharged only by a complete traversal with the same full
table, same order and all thirteen job bits. An unstarted job or a pending
donation leaves it open. Verify the first collar, least collar, output count
and (where available) overlap of each traversal before unrooting.

Run with --collect once to freeze the logs and maps from tmp/z-angular.
A subsequent run needs only that archive and the original search directory.
"""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import csv
import gzip
import json
from multiprocessing import get_context
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'research/b_universal'))
from census import dump_maps,load_maps
from five import decode

SEARCH=ROOT/'output/z-universal/angular-independent/search'
OUTPUT=SEARCH.parent/'continuation/prior'
WORK=ROOT/'tmp/z-angular'
RUNS=('verified','limited','test','a','b')
MASK=(1<<13)-1


def digest(data):
    return sha256(data).hexdigest()


def collect(work,search,archive):
    archive.mkdir(parents=True,exist_ok=True)
    # Only the worker's scheduling and stopping controls differ.  Reconstruct
    # both controlled versions from the original uncapped sources.
    original=work/'all'
    for name in ('menu.json','table','pins','parallel.cpp',*(p.name for p in sorted(original.glob('*.hpp')))):
        raw=(original/name).read_bytes()
        limited=raw
        if name=='parallel.cpp':
            limited=raw.replace(b'if (pool->next > pool->last)',b'if (!node_cap && pool->next > pool->last)').replace(
                       b'(budget == 0 && r.pending)',b'(budget == 0 && !node_cap && r.pending)')
        if name=='worker.hpp':
            limited=raw.replace(b'void visit(State &s) {',b'static const uint64_t node_cap = getenv("CAP") ? stoull(getenv("CAP")) : 0;\nvoid visit(State &s) {').replace(
                b'    s.live &= ~cut;\n    if (limit)',b'    if(node_cap && nodes>=node_cap)cut=required[root_family];\n    s.live &= ~cut;\n    if (limit)')
        verified=limited
        if name=='parallel.cpp':
            verified=limited.replace(b'    if (s.live)\n        visit(s);',b'    if (node_cap && getenv("FIVE_FREE")) root_family=0;\n    if (s.live)\n        visit(s);')
        assert limited==(work/'limited'/name).read_bytes(),name
        assert verified==(work/'verified'/name).read_bytes(),name
        (archive/(name+'.gz')).write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))
    for tag in RUNS:
        folder=work/('all' if tag=='test' else tag)
        logs=search if tag=='verified' else folder
        stem={'verified':'ordered','test':'test'}.get(tag,'run')
        for ext in ('log','stats'):
            (archive/f'{tag}.{ext}').write_bytes((logs/f'{stem}.{ext}').read_bytes())
        if tag in ('a','b'):
            # Remote receipts include only these three hashes and final totals.
            receipt=(work/f'{tag}.out').read_text().splitlines()[-4:]
            (archive/f'{tag}.receipt').write_text('\n'.join(receipt)+'\n')
        raw=(folder/(('closed' if stem=='run' else stem)+'.maps')).read_bytes()
        (archive/f'{tag}.maps.gz').write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))


def read_table(data,words,rings):
    lines=data.splitlines()
    n,m=map(int,lines[0].split())
    assert n==len(words)
    positions={w:i for i,w in enumerate(words)}
    directed={}
    first={}
    for line in lines[n+3:n+3+m]:
        idx,is_z,k,*tail=map(int,line.split())
        assert len(tail)==2*k+2 and tail[-2:]==[1,1]
        signature=tuple(tail[:-2:2])
        assert directed.setdefault(signature,idx)==idx
        first.setdefault(idx,signature)
    assert list(first)==list(range(len(rings)))
    for i,r in enumerate(rings):
        assert directed[tuple(positions[w] for w in r)]==i
    return directed,first


def owner(line,directed,first):
    job,*faces=line.split()
    assert 0<=int(job)<=12
    ids=[tuple(int(q.split(b'/')[1]) for q in face.split(b',')) for face in faces]
    index=min(directed[signature] for signature in ids)
    assert first[index]==ids[0]
    return index


def read_run(archive,tag,lo,hi,table):
    stats=json.loads((archive/f'{tag}.stats').read_text())
    if tag in ('a','b'):
        *keys,totals=(archive/f'{tag}.receipt').read_text().splitlines()
        assert json.loads(totals)==stats
        receipts={k:h for h,k in map(str.split,keys)}
        assert receipts=={p:digest(gzip.decompress((archive/(p+'.gz')).read_bytes()))
                          for p in ('table','pins','parallel.cpp')}
    stats_rows=(archive/f'{tag}.log').read_text().splitlines()
    assert stats['roots']==hi-lo==len(stats_rows)
    ledger={}
    trace=defaultdict(Counter)
    for i,line in enumerate(stats_rows,lo):
        j,n,k,done,elapsed,present,missed,weighted,rejected=line.split()
        assert int(j)==i and int(present)==MASK and int(done) in (0,1)
        assert int(missed)==(0 if int(done) else MASK)
        assert int(n)>=int(k)>=0 and int(n)<=int(weighted)<=int(n)*13
        if int(done):assert int(n)>0
        if tag in ('verified','limited') and not int(done):assert int(n)==90000
        ledger[i]=(int(n),int(k),int(done),int(weighted),int(rejected))
    assert stats['started_roots']==sum(n>0 for n,*_ in ledger.values())
    assert stats['open_roots']==sum(1-row[2] for row in ledger.values())
    assert bool(stats['open_roots'])==stats['timed_out']
    assert stats['nodes']==sum(row[0] for row in ledger.values())
    assert stats['closed']==sum(row[1] for row in ledger.values())
    with gzip.open(archive/f'{tag}.maps.gz','rb') as f:
        for line in f:
            i=owner(line,*table)
            assert i in ledger
            trace[i][line]+=1
    assert all(sum(trace[i].values())==k for i,(_,k,*_) in ledger.items())
    return ledger,trace


def main(args):
    output=args.out
    archive=output/'evidence'
    if args.collect:
        collect(args.work,args.search,archive)
    else:
        previous=json.loads((output/'coverage.json').read_text())
        for name,sha in previous['files'].items():
            assert digest((archive/name).read_bytes())==sha,name
        assert digest((args.search/'raw.json.gz').read_bytes())==previous['baseline_digest']
    menu=gzip.decompress((archive/'menu.json.gz').read_bytes())
    assert menu==(args.search/'menu.json').read_bytes()
    words,rings,info=json.loads(menu)
    n=len(rings)
    assert n==info['roots']==info['retained']
    decode.words=words
    table=read_table(gzip.decompress((archive/'table.gz').read_bytes()),words,rings)
    intervals=[(0,n),(0,n),(0,n),(1550,3100),(3100,n)]
    runs={tag:read_run(archive,tag,lo,hi,table) for tag,(lo,hi) in zip(RUNS,intervals,strict=True)}
    ledger,trace=runs['verified']
    assert (ledger,trace)==runs['limited']
    open_ids=[i for i in range(n) if not ledger[i][2]]
    assert open_ids==json.loads((args.search/'coverage.json').read_text())['runs']['ordered']['open_ids']
    with (args.search/'open-roots.tsv').open() as f:
        assert open_ids==[int(r['index']) for r in csv.DictReader(f,delimiter='\t')]
    # Check all overlaps, including duplicate runs of already settled roots.
    solved={}
    lines=defaultdict(set)
    for tag in RUNS:
        log,raw=runs[tag]
        for i,row in log.items():
            if row[2]:
                if i in solved:
                    old,old_raw=runs[solved[i]]
                    assert old[i]==row and old_raw[i]==raw[i]
                else:solved[i]=tag
            if i in open_ids:lines[i].update(raw[i])
    for tag,(log,raw) in runs.items():
        for i,row in log.items():
            if i in solved:
                full,t=runs[solved[i]]
                assert row[0]<=full[i][0] and raw[i]<=t[i]
    todo=sorted(set(open_ids)-solved.keys())
    print('verified ordered frontiers',len(open_ids),'to',len(todo),flush=True)
    base=load_maps(args.search/'raw.json.gz')
    new={True:set(),False:set()}
    seen=set()
    table=[]
    with get_context('fork').Pool(args.workers) as pool:
        for i in open_ids:
            codes=set(pool.imap_unordered(decode.decode,(line.decode() for line in lines[i]),chunksize=12))
            assert seen.isdisjoint(codes)
            seen.update(codes)
            if trace[i]:
                assert set(pool.imap_unordered(decode.decode,(line.decode() for line in trace[i]),chunksize=12))<=base
            novel=codes-base
            new[i in solved].update(novel)
            tag=solved.get(i)
            row=runs[tag][0][i] if tag else None
            table.append([i,''.join(w[0] for w in rings[i]),' '.join(rings[i]),tag or 'open',
                          row[0] if row else '',row[1] if row else '',len(codes),len(novel)])
    with (output/'roots.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['index','face','stars','completed_by','complete_nodes','complete_closed','seen_codes','new_codes'])
        writer.writerows(table)
    with (output/'open-roots.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['index','face','stars'])
        writer.writerows(row[:3] for row in table if row[0] in todo)
    dump_maps(output/'raw.json.gz',new[True]|new[False])
    dump_maps(output/'from-complete.json.gz',new[True])
    dump_maps(output/'from-open.json.gz',new[False])
    report=dict(roots=n,ordered_open=open_ids,open_ids=todo,exhausted=n-len(todo),
                additional={tag:sorted(i for i in open_ids if solved.get(i)==tag) for tag in RUNS[2:]},
                baseline=len(base),novel=len(new[True]|new[False]),novel_complete=len(new[True]),
                novel_open=len(new[False]),merged=len(base|seen),
                files={p.name:digest(p.read_bytes()) for p in sorted(archive.iterdir())},
                baseline_digest=digest((args.search/'raw.json.gz').read_bytes()))
    if not args.collect:assert report==previous
    (output/'coverage.json').write_text(json.dumps(report,indent=2)+'\n')
    print({k:v for k,v in report.items() if k not in ('files','baseline_digest','ordered_open')},flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--collect',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--work',type=Path,default=WORK)
    p.add_argument('--search',type=Path,default=SEARCH)
    p.add_argument('--out',type=Path,default=OUTPUT)
    main(p.parse_args())
