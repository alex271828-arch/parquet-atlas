"""Search fold charts from balanced disks or two hinges that reach the whole body."""
import argparse
import fcntl
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent


def plan(faces):
    """Combinatorial eligibility; no geometry from another run or case is consulted."""
    result=subprocess.run([sys.executable,'-B',str(HERE/'engine.py'),'--discover'],input=json.dumps(faces),
                          text=True,stdout=subprocess.PIPE,check=True)
    return json.loads(result.stdout)


def solve(input_path,out,workers=4,*,seconds=120,depth=16,max_rows=150000,wider=False):
    """Prove absence by interval exclusion or return the unresolved signed frontier."""
    out=Path(out);out.mkdir(parents=True,exist_ok=True);input_path=Path(input_path)
    if workers<1 or seconds<0 or not 1<=depth<=28 or max_rows<1:raise ValueError('Invalid disk coverage limits')
    marker=out/'source.json'
    def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
    algorithm=['canonical.py','search.py','plans.py','compile.py','kernel.cpp','third_fold.hpp','rank.py']+(['deep.py','companion.py'] if wider else [])
    sys.path.insert(0,str(HERE.parent))
    from checkpoint_compatibility import disk_source_identity, disk_source_compatible
    stamp={'faces_sha256':digest(input_path),'program_sources':disk_source_identity(algorithm)}
    with (out/'.disk.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise ValueError('A disk search is already active in this directory')
        if marker.exists():
            if not disk_source_compatible(json.loads(marker.read_bytes()),stamp,algorithm):
                raise ValueError('Different disk input or algorithm')
        else:
            if any(p.name!='.disk.lock' for p in out.iterdir()):raise ValueError('Disk search needs a fresh output')
            tmp=out/'.source.tmp';tmp.write_text(json.dumps(stamp,indent=2)+'\n');tmp.replace(marker)
        unavailable=out/'unsupported.json'
        if unavailable.exists():
            reason=json.loads(unavailable.read_bytes())
            if reason['faces_sha256']!=stamp['faces_sha256']:raise ValueError('Different unsupported chart input')
            return reason
        cmd=[sys.executable,'-B',str(HERE/'search.py'),str(input_path.resolve()),str(out.resolve()),
             '--canonical-order','--workers',str(workers),'--seconds',str(seconds),'--depth',str(depth),'--max-rows',str(max_rows)]
        if wider:cmd.append('--wider')
        if (out/'run.json').is_file():cmd.append('--resume')
        subprocess.run(cmd,check=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
    if unavailable.is_file():return json.loads(unavailable.read_bytes())
    raw=json.loads((out/'run.json').read_bytes());complete=raw['global_search_complete']
    return dict(route='balanced disk or whole-body hinge pair',status='empty' if complete else 'open',
                complete=complete,global_search_complete=complete,accepted_count=0 if complete else None,realizations=[],
                reason='Complete signed two-fold domain excluded' if complete else 'Signed two-fold rectangles remain',
                pending=raw['history'][-1]['words'] if raw['history'] else None,
                evidence=['run.json','selection.json','plan.json',*raw.get('companion_receipts',{}),raw['frontier']])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--discover',action='store_true');a=p.parse_args()
    if a.discover:
        import importlib.util
        spec=importlib.util.spec_from_file_location('disk_cover',HERE/'search.py')
        mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
        fs=json.load(sys.stdin)
        if len(set().union(*fs))>64:
            print('null');raise SystemExit
        from canonical import canonicalize
        fs,input_vertices,_=canonicalize(fs)
        candidates,total=mod.plans(fs,21,24)
        selected=next((c for c in candidates if mod.circuit(c[4]) is not None),None)
        if selected:
            cost,axes,base,ids,first=selected
            print(json.dumps(dict(route='disk interval charts',candidate_schedules=total,structural_shortlist=len(candidates),first_hinges=[[input_vertices[v] for v in ax] for ax in axes],
                                  first_sphere_counts=list(cost[:3]),usable_if='At least one shortlisted schedule has two measured-ray pivots and interval-tested closure equations.')))
        else:print('null')
