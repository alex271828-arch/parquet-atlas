"""Verified algebraic link assignments or interval exclusions on complete maps."""
from collections import Counter,defaultdict
import argparse,gzip,json,multiprocessing as mp,subprocess,shlex,os,time,tempfile
from collect import G,Path,require
from certify import links
from cone.star_cache import StarCache
from pentagon_links import verify

def interval(fans,n):
    data=f'1 {len(fans)} {n}\n'+''.join(w+' '+' '.join(map(str,ee))+'\n' for w,ee in fans)
    return subprocess.check_output([BIN],input=data,text=True).split()

def solve(task):
    idx,text,old=task
    row=json.loads(text)
    pairs,fans=links(row['faces'])
    n=len(pairs)
    cert=None
    out=dict(line=idx,d=row['d'])
    try:
        if old and old['status']!='interval':
            cert=old['witness']
            flat=verify(fans,n,cert)
        else:
            guess=None if old else cache.predict(fans,n)
            if guess is not None:
                cert,flat=guess
            else:
                line=interval(fans,n)
                require(int(line[0])==1,'wrong response')
                if line[1]=='1':
                    out.update(status='interval',nodes=int(line[2]),depth=int(line[3]))
                else:
                    require(line[1]=='0' and len(line)==4+n,'wrong box length')
                    cert,flat=cache.solve(fans,list(map(float,line[4:])))
        if cert is not None:
            out.update(status='flat' if flat else 'strict',flat=flat,witness=cert)
    except Exception as err:
        if old:raise
        out.update(status='open',reason=repr(err))
    if old:require(out==old,'failed replay')
    return out,text if out['status'] in ('strict','open') else None

def tasks(folder,replay):
    old=gzip.open(folder/'folds.jsonl.gz','rt') if replay else None
    with (folder/'pending.jsonl').open() as f:
        for i,text in enumerate(f,1):
            yield i,text,json.loads(next(old)) if old else None
    if old:
        require(not old.read(),'unmatched verdicts')
        old.close()

def run(folder,workers,replay):
    global BIN,cache
    cache=StarCache()
    data=defaultdict(Counter)
    start=time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        BIN=Path(tmp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++20','-DZ_LINK_DEPTH=200',G/'link_boxes.cpp','-o',BIN],check=True)
        dest=Path(tmp) if replay else folder
        with mp.get_context('fork').Pool(workers) as pool,gzip.open(dest/'folds.jsonl.gz','wt',compresslevel=2) as f, (dest/'cores.jsonl').open('w') as cores,(dest/'open.jsonl').open('w') as pending:
            for i,(out,text) in enumerate(pool.imap(solve,tasks(folder,replay),chunksize=48),1):
                require(i==out['line'],'order')
                data[out['d']][out['status']]+=1
                print(json.dumps(out,separators=(',',':')),file=f)
                if text:(cores if out['status']=='strict' else pending).write(text)
                if i%5000==0:print(i,round(time.monotonic()-start,2),flush=True)
        budget=json.loads((folder/'summary.json').read_text())['by_deficit']
        for d,r in budget.items():require(sum(data[int(d)].values())==r['pending'],'missing map')
        require(set(data)==set(map(int,budget)),'new deficit')
        (dest/'fold-counts.json').write_text(json.dumps(dict(sorted(data.items())),indent=2)+'\n')
        if replay:
            for name in ['cores.jsonl','fold-counts.json','open.jsonl']:
                require((folder/name).read_bytes()==(dest/name).read_bytes(),name)
        print(data, time.monotonic()-start,flush=True)
        require(not any(t['open'] for t in data.values()),'unresolved maps')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--replay',action='store_true')
    run(**vars(p.parse_args()))
