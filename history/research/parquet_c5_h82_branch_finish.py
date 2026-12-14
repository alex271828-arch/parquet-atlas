"""Finish the unrestricted branching census in independent canonical-prefix shards.

A compact JSON line is written per finished shard. Restarting uses the same
manifest and skips its completed shards. No individual map is written to disk.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import hashlib
import json
import math
import os
import shlex
from pathlib import Path
import subprocess
import threading
import time
import tempfile

from parquet_c5_h82_branch_quotient_sweep import parents, seed_groups


WORKER=threading.local()
PROCESSES=[]
START_LOCK=threading.Lock()
MAX_NODES=2**63-1


def counters(path):
    with path.open() as f:
        return {(r['parent'],r['first_rim_identifications']):r for r in csv.DictReader(f) if r.get('cutoffs')}


def write_seed(dirpath, seed):
    _,faces,holes,typings,_,_=seed
    dirpath.mkdir(exist_ok=True)
    with (dirpath/'seed').open('w') as f:
        print(16,file=f)
        for i,vs in enumerate(faces):
            print(len(vs),*vs,sum(1<<w for w in {t[i] for t in typings}),file=f)
        print('holes',len(holes),file=f)
        for h in holes: print(len(h),*h,file=f)
    (dirpath/'rows').write_text(''.join(' '.join(map(str,t))+'\n' for t in sorted(typings)))


def make_manifest(args):
    seeds=seed_groups(args.quotients)
    prior={}
    for detail in args.prior:
        for key,row in counters(detail).items():
            if key not in prior or prior[key]['limited']=='1':prior[key]=row
    estimates=defaultdict(list)
    if args.estimate:
        with args.estimate.open() as f:
            for r in csv.DictReader(f):
                estimates[r['parent'],r['quotient']].append(float(r['node_estimate']))
    entries=[]
    for label,masks in parents():
        shape=label.replace(' ','')
        for seed in seeds.get(shape,[]):
            q,_,_,_,group,_=seed; key=(shape,q); prev=prior.get(key)
            if prev and prev['limited']=='0' and prev['cutoffs']=='0':
                entries.append({'shape':shape,'quotient':q,'exact':int(prev['minimum_orbits']),
                                'leaves':int(prev['leaves']),'nodes':int(prev['nodes'])})
                continue
            e=estimates.get(key,[]); expected=max([30000,sum(e)/len(e)] if e else [1000000])
            parts=max(8,min(96,math.ceil(expected/350000)))
            index=f'seed-{len(entries)}';write_seed(args.work/index,seed)
            entries.append({'shape':shape,'mask':masks,'quotient':q,'group':group,'data':index,
                            'parts':parts,'depth':3 if parts<24 else 4,'weight':expected/parts})
    return entries


def init(binary,local_jobs,ssh_sessions):
    with START_LOCK:
        slot=len(PROCESSES)
        if slot<local_jobs:
            command=[str(binary),'--batch-shards']
            WORKER.remote_root=None
        else:
            command,WORKER.remote_root=ssh_sessions[(slot-local_jobs)//8]
        WORKER.command=command
        WORKER.process=subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
        PROCESSES.append(WORKER.process)


def count(job):
    idx,entry,part,base=job
    if WORKER.remote_root is not None:
        base=WORKER.remote_root/'exact'/entry['data']
    spec=[entry['shape'],entry['mask'],MAX_NODES,100,base/'seed',base/'rows',part,entry['parts'],entry['depth']]
    proc=WORKER.process
    tic=time.monotonic()
    for attempt in range(3):
        proc=WORKER.process
        try:
            print(*spec,file=proc.stdin,flush=True)
            line=proc.stdout.readline()
            if line: break
        except BrokenPipeError:
            pass
        if attempt==2: raise RuntimeError(f'search worker exited on seed {idx}, shard {part}')
        with START_LOCK:
            proc.wait()
            slot=PROCESSES.index(proc)
            WORKER.process=subprocess.Popen(WORKER.command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
            PROCESSES[slot]=WORKER.process
    r={k:int(v) for k,v in (field.split('=') for field in line.split())}
    if r['limited'] or r['size_pruned'] or r['cutoffs'] or r['group']!=entry['group']:
        raise RuntimeError(f'incomplete shard {idx}/{part}: {r}')
    return {'seed':idx,'shard':part,'labels':r['leaves'],'orbits':r['canonical'],'orbit_weight':r['orbit_weight'],
            'nodes':r['nodes'],'open_labels':r['open'],'gram_rejected':r['gram_rejected'],'seconds':round(time.monotonic()-tic,2)}


def report(entries,done,destination):
    stats=defaultdict(Counter)
    for idx,e in enumerate(entries):
        a=stats[e['shape']]; a['seeds']+=1
        if 'exact' in e:
            a['exhausted']+=1;a['orbits']+=e['exact'];a['nodes']+=e['nodes'];a['leaves']+=e['leaves'];continue
        rows=[done[idx,j] for j in range(e['parts']) if (idx,j) in done]
        s=Counter();
        for r in rows:s.update({k:r[k] for k in ('orbits','orbit_weight','labels','nodes','gram_rejected')})
        if len(rows)==e['parts']:
            if s['orbit_weight']!=s['labels']:raise RuntimeError(f'orbit audit failed for {e}: {s}')
            a['exhausted']+=1
        a['orbits']+=max(s['orbits'],(s['labels']+e['group']-1)//e['group'])
        a['nodes']+=s['nodes'];a['leaves']+=s['labels'];a['gram']+=s['gram_rejected']
    draft=destination.with_suffix('.partial')
    with draft.open('w') as f:
        w=csv.writer(f);w.writerow(['parent','first_layer_orbits','exhausted_first_layers','accepted_nodes','labelled_layers_seen','orbits_at_least','exact_for_filters','maximum_added_faces_in_scope'])
        for label,_ in parents():
            s=stats[label.replace(' ','')];w.writerow([label,s['seeds'],s['exhausted'],s['nodes'],s['leaves'],s['orbits'],int(s['seeds']==s['exhausted']),'unrestricted'])
    draft.replace(destination)


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('binary',type=Path);ap.add_argument('quotients',type=Path);ap.add_argument('work',type=Path)
    ap.add_argument('--prior',type=Path,action='append',default=[],help='unrestricted completed-seed records under identical filters')
    ap.add_argument('--estimate',type=Path,help='optional estimates to balance shard sizes')
    ap.add_argument('--jobs',type=int,default=8)
    ap.add_argument('--remote-host')
    ap.add_argument('--remote-root',type=Path)
    ap.add_argument('--remote-jobs',type=int,default=0)
    ap.add_argument('--ssh-key',type=Path)
    args=ap.parse_args(); args.work=args.work.resolve();args.work.mkdir(parents=True,exist_ok=True)
    binary=args.binary.resolve(); manifest=args.work/'manifest.json';log=args.work/'finished.jsonl'
    signature={k:digest(v) for k,v in {'binary':binary,'quotients':args.quotients,'Z':Path(os.environ['H82_Z_TABLE']),'P':Path(os.environ['H82_P_TABLE'])}.items()}
    if manifest.exists():
        stored=json.loads(manifest.read_text());assert signature==stored['signature'];entries=stored['entries']
    else:
        entries=make_manifest(args);draft=manifest.with_suffix('.partial');draft.write_text(json.dumps({'signature':signature,'entries':entries}));draft.replace(manifest)
    done={}
    if log.exists():
        for line in log.read_text().splitlines():
            r=json.loads(line);key=(r['seed'],r['shard']);assert key not in done;done[key]=r
    todo=[(i,e,j,args.work/e['data']) for i,e in enumerate(entries) if 'parts' in e for j in range(e['parts']) if (i,j) not in done]
    todo.sort(key=lambda j:(-j[1]['weight'],j[2],j[0]))
    total=len(done)+len(todo);previous=time.monotonic()
    print(f'{len(entries)} first-layer orbits, {total} shards, {len(todo)} outstanding',flush=True)
    report(entries,done,args.work/'totals.csv')
    sockets=tempfile.TemporaryDirectory(prefix='h82-count-',dir='/tmp')
    sessions=[];masters=[]
    if args.remote_jobs:
        if not all((args.remote_host,args.remote_root,args.ssh_key)):
            ap.error('remote workers require a host, directory and SSH key')
        for i in range(math.ceil(args.remote_jobs/8)):
            ssh=['ssh','-o','BatchMode=yes','-o','StrictHostKeyChecking=yes','-i',str(args.ssh_key),
                 '-S',f'{sockets.name}/c{i}']
            subprocess.run([*ssh,'-M','-fN','-o','ControlPersist=2m',args.remote_host],check=True)
            masters.append(ssh)
            run=f'cd {shlex.quote(str(args.remote_root))} && H82_P_TABLE=pentagon.rows H82_Z_TABLE=frontier-z.txt exec ./finish --batch-shards'
            sessions.append(([*ssh,args.remote_host,run],args.remote_root))
    with log.open('a') as records, ThreadPoolExecutor(args.jobs+args.remote_jobs,initializer=init,initargs=(binary,args.jobs,sessions)) as pool:
        futures=[pool.submit(count,j) for j in todo]
        for future in as_completed(futures):
            r=future.result();print(json.dumps(r,separators=(',',':')),file=records,flush=True);done[r['seed'],r['shard']]=r
            if time.monotonic()-previous>=60:
                report(entries,done,args.work/'totals.csv');previous=time.monotonic()
                print(f'{len(done)}/{total} shards ({100*len(done)/total:.1f}%)',flush=True)
    for p in PROCESSES:
        p.stdin.close()
        if p.wait():raise RuntimeError('worker exited unsuccessfully')
    for ssh in masters:subprocess.run([*ssh,'-O','exit',args.remote_host],check=False)
    sockets.cleanup()
    report(entries,done,args.work/'totals.csv');print(f'{len(done)}/{total} shards complete',flush=True)

if __name__=='__main__':main()
