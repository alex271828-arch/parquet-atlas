"""Run an inclusive H range; reserve disjoint ranges and resume each body."""
import argparse,contextlib,fcntl,hashlib,json,math,os,signal,subprocess,sys,time,uuid
from pathlib import Path
ENGINE=Path(__file__).resolve().parents[1]
HERE=ENGINE.parent/'hexagon-catalogue'

def save(path,row):
 path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name(path.name+'.'+str(os.getpid())+'.tmp')
 with tmp.open('w') as f:json.dump(row,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
 os.replace(tmp,path)

def parse_range(text):
 parts=text.upper().split('-')
 if len(parts) not in (1,2):raise ValueError('Use H1-H100, 1-100, or H1')
 values=[int(x.removeprefix('H')) for x in parts];lo=values[0];hi=values[-1]
 if not 1<=lo<=hi<=22105:raise ValueError('Range must lie within H1-H22105')
 return lo,hi

@contextlib.contextmanager
def reserve(root,lo,hi):
 root.mkdir(parents=True,exist_ok=True);claim=None
 with (root/'registry.lock').open('a+') as registry:
  fcntl.flock(registry,fcntl.LOCK_EX)
  for path in root.glob('*.claim'):
   with path.open('r+') as other:
    try:fcntl.flock(other,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
     row=json.load(other)
     if max(lo,row['first'])<=min(hi,row['last']):
      raise RuntimeError(f"Range overlaps active H{row['first']}-H{row['last']} (PID {row['pid']}).")
    else:path.unlink() # No owner: a completed or interrupted reservation.
  path=root/(uuid.uuid4().hex+'.claim');claim=path.open('w+')
  fcntl.flock(claim,fcntl.LOCK_EX)
  json.dump(dict(first=lo,last=hi,pid=os.getpid()),claim);claim.flush();os.fsync(claim.fileno())
 try:yield claim.fileno()
 finally:
  claim.close() # Inherited descriptors keep the claim live while a child runs.

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('range');p.add_argument('--workers',type=int,default=4)
 p.add_argument('--seconds',type=float,default=600,help='soft allowance per body per invocation; 0 unlimited')
 p.add_argument('--out',type=Path,required=True);p.add_argument('--parent',type=Path,required=True);a=p.parse_args()
 engine=ENGINE
 parent=a.parent.resolve()
 if not (parent/'bindings').is_dir() or not (parent/'inputs').is_dir():p.error('Choose the v226 parent results directory')
 if a.out.resolve().is_relative_to(parent) or parent.is_relative_to(a.out.resolve()):p.error('Use separate parent and child results directories')
 if not (engine/'batch/resolve.py').is_file():p.error('Engine has no batch/resolve.py')
 try:lo,hi=parse_range(a.range)
 except ValueError as e:p.error(str(e))
 if a.workers<1 or a.seconds<0 or not math.isfinite(a.seconds):p.error('Use positive workers and a nonnegative finite allowance')
 out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
 index=json.loads((HERE/'H-index.json').read_text());source=HERE/'H-candidates.jsonl'
 digest=hashlib.sha256();records={}
 with source.open('rb') as stream:
  for i,line in enumerate(stream,1):
   digest.update(line)
   if lo<=i<=hi:
    row=json.loads(line)
    if row['candidate_id']!=index['candidates'][i-1]['candidate_id']:raise ValueError('Catalogue ID mismatch')
    records[i]=row
 if digest.hexdigest()!=index['source_sha256'] or len(records)!=hi-lo+1:raise ValueError('Catalogue hash or range mismatch')
 sys.path.insert(0,str(engine));sys.path.insert(0,str(engine/'batch'))
 from reference import software_identity
 from run_pass81 import read_outcome
 from parent_results import parent_outcome
 solver_identity=software_identity()
 batch_identity=hashlib.sha256(b''.join(f.relative_to(engine/'batch').as_posix().encode()+b'\0'+f.read_bytes() for f in sorted((engine/'batch').rglob('*.py')))).hexdigest()
 summary=out/'batches'/f'H{lo}-H{hi}.json';rows={};stop_signal=None;child=None
 def stop(sig,_):
  nonlocal stop_signal
  stop_signal=stop_signal or sig
 def publish(state,active=None):
  save(summary,dict(first=lo,last=hi,state=state,active=active,workers_per_body=a.workers,seconds_per_body=a.seconds,
     cases=rows,unvisited_count=(hi-lo+1)-len(rows),equivalence='Unlabelled prescribed-face bodies up to rotations and translations',independent_replay=False))
 handlers={sig:signal.signal(sig,stop) for sig in (signal.SIGINT,signal.SIGTERM)}
 try:
  with reserve(HERE/'.range-locks',lo,hi) as claimfd:
   publish('running')
   for number,row in records.items():
    if stop_signal:break
    name=f'H{number}';directory=out/name;input_path=out/'inputs'/(name+'.json')
    text=json.dumps(row,indent=2)+'\n'
    inherited=parent_outcome(parent,name,row,hashlib.sha256(text.encode()).hexdigest(),index['source_sha256'])
    if inherited is not None:
     rows[name]=inherited
     save(out/'inherited'/(name+'.json'),inherited)
     print(f"{name}: inherited v226 {inherited['status']}, total {inherited['accepted_count']}",flush=True)
     publish('running');continue
    if input_path.exists() and input_path.read_text()!=text:raise ValueError(f'{name}: input file changed')
    if not input_path.exists():save(input_path,row)
    identity=dict(candidate_id=row['candidate_id'],input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),solver_identity=solver_identity,batch_identity=batch_identity)
    receipt=out/'bindings'/(name+'.json')
    if receipt.exists():
     saved=json.loads(receipt.read_text())
     if saved!=identity:
      transition=json.loads((engine/'batch/parent-reader-transition.json').read_bytes())
      previous=dict(identity,batch_identity=transition['previous'])
      if batch_identity!=transition['current'] or saved!=previous:
       raise ValueError(f'{name}: source binding changed; use a new --out')
    elif directory.exists():raise ValueError(f'{name}: existing output has no wrapper binding; use a new --out')
    else:save(receipt,identity)
    result=directory/'listing-result.json'
    if result.exists() and json.loads(result.read_text()).get('global_search_complete'):
     rows[name]=dict(read_outcome(directory,0,'listing-result.json'),reused=True)
     print(f"{name}: retained completed result, {rows[name]['accepted_count']} realization class(es)",flush=True);publish('running');continue
    cmd=[sys.executable,'-B',str(engine/'batch/resolve.py'),'--input',str(input_path),'--out',str(directory),'--workers',str(a.workers),'--seconds',str(a.seconds)]
    resume=(directory/'manifest.json').exists()
    if resume:cmd.append('--resume')
    print(f"{name}: {'resuming' if resume else 'starting'}; log {out/'logs'/(name+'.log')}",flush=True)
    publish('running',name);(out/'logs').mkdir(exist_ok=True)
    try:
     with (out/'logs'/(name+'.log')).open('a') as log:
      child=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True,pass_fds=(claimfd,))
      forwarded=False;last=time.monotonic()
      while child.poll() is None:
       if stop_signal and not forwarded and (directory/'manifest.json').exists():child.terminate();forwarded=True
       if time.monotonic()-last>=30:
        print(f'{name}: running; progress saved in {directory}',flush=True);last=time.monotonic()
       time.sleep(.25)
      code=child.returncode;child=None
     rows[name]=read_outcome(directory,code,'listing-result.json')
    except (OSError,ValueError,KeyError,TypeError) as e:rows[name]=dict(status='error',accepted_count=None,reason=str(e))
    print(f"{name}: {rows[name]['status'].upper()}, total {rows[name]['accepted_count'] if rows[name]['accepted_count'] is not None else 'unknown'}",flush=True)
    publish('running')
    if rows[name]['status']=='interrupted':stop_signal=stop_signal or signal.SIGINT
   publish('interrupted' if stop_signal else 'finished')
 finally:
  if child is not None and child.poll() is None:child.terminate();child.wait()
  for sig,handler in handlers.items():signal.signal(sig,handler)
 print(f'Summary: {summary}',flush=True)
 if stop_signal:return 128+stop_signal
 return 2 if any(r['status']=='error' for r in rows.values()) else 3 if any(r['status']=='open' for r in rows.values()) else 0
if __name__=='__main__':
 try:sys.exit(main())
 except (ValueError,RuntimeError) as e:print(str(e),file=sys.stderr);sys.exit(2)
