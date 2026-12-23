"""Derive a second, face-list-only hinge grid for a recognized contact chart."""
import argparse
import fcntl
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic
from types import SimpleNamespace

HERE=Path(__file__).resolve().parent
SOFTWARE=HERE/'software'
FRAGMENT=SOFTWARE/'regular-face-fragment-folder-v3.1'
CONTACT=SOFTWARE/'c50-closure-search/contact'
# Planning is optional. This finite disk budget does not exclude any body.
MAX_DISK_FACES=25
TARGET_DEPTH=9
AIRTIME=10.

def _digest(data):
    return sha256(data).hexdigest()

def _write(path,value):
    temporary=path.with_suffix('.new')
    temporary.write_text(json.dumps(value,indent=2)+'\n');temporary.replace(path)

def _worker(faces_path,out,workers):
    # The compiler and contact checker each have an old module named "search".
    # The subprocess isolates the planner. Qualify the independent recognizer.
    sys.path.insert(0,str(FRAGMENT))
    import fragment_plan
    sys.path.insert(0,str(FRAGMENT/'cover'))
    import geometric,early_arm,extension_prefix,run_global
    location=importlib.util.spec_from_file_location('aux_contact',CONTACT/'search.py')
    recognizer=importlib.util.module_from_spec(location);location.loader.exec_module(recognizer)
    raw=faces_path.read_bytes();data=json.loads(raw);faces=data['faces'] if isinstance(data,dict) else data
    dependencies={Path(m.__file__).resolve() for m in sys.modules.values() if getattr(m,'__file__',None) and Path(m.__file__).resolve().is_relative_to(SOFTWARE)}
    dependencies.update((FRAGMENT/'cover').glob('*.hpp'))
    dependencies.update([CONTACT/'search.py',Path(geometric.NATIVE)/'interval_kernel.hpp',Path(geometric.NATIVE)/'jet_kernel.hpp'])
    source_sha=_digest(b''.join(str(f.relative_to(SOFTWARE)).encode()+b'\0'+f.read_bytes() for f in sorted(dependencies)))
    key=dict(input_sha256=_digest(raw),source_sha256=source_sha,driver_sha256=_digest(Path(__file__).read_bytes()),target_depth=TARGET_DEPTH)
    receipt=out/'auxiliary.json'
    if receipt.exists():
        old=json.loads(receipt.read_bytes())
        if old['key']!=key:raise ValueError('Auxiliary checkpoint belongs to a different input or source version.')
        if old['status']=='unsupported':return
        if old['status']=='available':
            plan=out/'plan.json';cover=out/'cover';source=cover/'run.json'
            if _digest(plan.read_bytes())!=old['plan_sha256'] or _digest(source.read_bytes())!=old['source_manifest_sha256']:
                raise ValueError('Changed auxiliary plan or coverage manifest.')
            grid=json.loads(source.read_bytes())
            if grid['plan_sha256']!=old['plan_sha256'] or sorted((p['source_chart'],*p['source_quadrant']) for p in grid['parts'])!=[(c,1,y) for c in range(4) for y in (0,1)]:
                raise ValueError('Incomplete auxiliary chart cover.')
            for part in grid['parts']:
                c=part['source_chart'];x,y=part['source_quadrant'];name=part['frontier']
                if Path(name).name!=name or _digest((cover/f'c{c}-q{x}{y}'/name).read_bytes())!=part['frontier_sha256']:
                    raise ValueError('Changed auxiliary shard frontier.')
            return
    elif any(f.name!='.auxiliary.lock' for f in out.iterdir()):
        raise ValueError('Auxiliary destination must be fresh or contain its own matching checkpoint.')
    started=monotonic()
    if not receipt.exists():_write(receipt,dict(key=key,status='planning'))
    models=recognizer.recognize(faces)
    def match(p):
        schedule=p['schedule'];labels=p['disk_to_input_labels'];disk=p['disk_faces']
        def face_keys(i):return {labels[v] for v in disk[i]}
        seq=schedule['witness']['steps']
        if len(seq)<2 or any(k['op']!='fold' for k in seq[:2]):return None
        base=face_keys(schedule['face'])
        axes=[{labels[v] for v in e} for e in schedule['seed_folds']]
        moving=[face_keys(k['to_face']) for k in seq[:2]]
        for m in models[:1]:
            v=m['roles']
            if (base=={v['hub'],v['a'],v['e']} and axes==[{v['e'],v['hub']},{v['e'],v['a']}]
                    and moving==[{v['e'],v['hub'],v['p']},set(m['pinned_pentagon'])]):return m
        return None
    plan_file=out/'plan.json'
    if not plan_file.exists():
        found=None
        if models:
            for p,circuit in fragment_plan.locate(faces,min(len(faces),MAX_DISK_FACES)):
                if len(circuit['seed_edges'])==2 and len(circuit['heights'])<=7 and match(p):
                    found=p;break
        if not found:
            _write(receipt,dict(key=key,status='unsupported',reason='No self-contained two-hinge schedule with the required base, hinge order, attached panels and at most seven signed lifts.',planning_seconds=monotonic()-started));return
        found['whole_body_faces']=faces
        found['scope']='Necessary auxiliary chart for properly embedded whole bodies, determined by the face incidences alone.'
        _write(plan_file,found)
    plan=json.loads(plan_file.read_bytes());compatible=match(plan)
    if not compatible or plan['whole_body_faces']!=faces:raise ValueError('Incompatible auxiliary hinge schedule')
    prior=json.loads(receipt.read_bytes());ph=_digest(plan_file.read_bytes())
    if prior.get('plan_sha256',ph)!=ph:raise ValueError('Changed auxiliary plan checkpoint.')
    planning_seconds=prior.get('planning_seconds',monotonic()-started)
    _write(receipt,dict(key=key,status='building',plan_sha256=ph,planning_seconds=planning_seconds,contact=compatible['contact']))
    # The generated C++ executable is compiled and cached only here, keyed by
    # its exact model and numeric headers. No binary from another run can enter.
    scratch=out/'native';scratch.mkdir(exist_ok=True);os.environ['TMPDIR']=str(scratch)
    import tempfile
    tempfile.tempdir=str(scratch)
    cover=out/'cover'
    elapsed=monotonic()
    opts=SimpleNamespace(plan=plan_file,out=cover,workers=workers,seed=None,jets=7,depth=TARGET_DEPTH,seconds=AIRTIME)
    for attempt in range(2):
        state=run_global.run(opts)
        if all(p['complete'] or p['depth']>=TARGET_DEPTH and not p['interrupted'] for p in state['parts']):break
    # Each stage covers the entire domain even if a part is interrupted.
    # Its pending cells, at all attained levels, remain in the foreign index.
    status=dict(key=key,status='available',plan_sha256=ph,contact=compatible['contact'],planning_seconds=planning_seconds,
               grid_seconds=monotonic()-elapsed,source_manifest_sha256=_digest((cover/'run.json').read_bytes()),parts=len(state['parts']),
               pending=state['pending'],fraction=state['pending_fraction'],compilation_root='native',
               scope='All fold charts/signs covered with every unfinished rectangle retained; a nonempty auxiliary grid is not a realization count.')
    _write(receipt,status)

def build(faces_path:Path,out:Path,workers:int)->Path|None:
    """Return a complete-domain necessary grid or None when the schedule is unsupported."""
    if workers<1:raise ValueError('Expected at least one worker.')
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True);faces_path=Path(faces_path).resolve()
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    with (out/'.auxiliary.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),str(faces_path),str(out),'--workers',str(workers),'--worker'],check=True,env=env)
    return out if json.loads((out/'auxiliary.json').read_bytes())['status']=='available' else None

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--workers',type=int,default=4);p.add_argument('--worker',action='store_true')
    a=p.parse_args()
    if a.worker:_worker(a.input,a.out,a.workers)
    else:print(build(a.input,a.out,a.workers),flush=True)
