"""Keep a strip proof over all labels separate from a representative-only proof."""
from hashlib import sha256
import fcntl
import json
from pathlib import Path
import subprocess
import sys

from strip_backend import STRIP14, choose_pair, info, solve_strip as solve_representatives


def plan_strip(faces):
    result=subprocess.run([sys.executable,'-B',__file__],input=json.dumps(faces),text=True,
                          stdout=subprocess.PIPE,check=True)
    return json.loads(result.stdout)


def discover(faces):
    # Keep v14's top-level imports isolated from the v15 dispatcher.
    sys.path.insert(0,str(STRIP14))
    if len({v for f in faces for v in f})>64:
        return None
    import solve as geometry
    compiler=geometry.load_plan()
    if any(len(f) not in (3,5) for f in faces):
        from mixed_strip import MixedCompiler
        compiler=MixedCompiler(compiler)
    try:model=compiler.compile(faces)
    except (ValueError,AssertionError,KeyError,StopIteration):return None
    plan=info(faces,model)
    from strip.cycle import recognize
    plan['frame_cycle']=recognize(geometry,faces,model)
    return plan


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path,data):
    tmp=path.with_name(path.name+'.new')
    tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)


def full_domain(faces,out,cycle,rule,seconds):
    # The old frame routine compares successive copies in *all* possible local
    # states. This solver starts at the full chart roots in its own directory;
    # it never reads cells from a representative search or applies an order cut.
    stamp=dict(schema='v16.3.3-star-unrestricted-frame-cycle',faces_sha256=sha256(
        json.dumps(faces,separators=(',',':')).encode()).hexdigest(),frame_cycle=cycle,
        router_sha256=digest(Path(__file__)),backend_sha256=digest(STRIP14/'solve.py'))
    manifest=out/'manifest.json';source=out/'frame-input.json';sub=out/'whole-domain'
    if manifest.exists():
        if json.loads(manifest.read_text())!=stamp or json.loads(source.read_text())!={'faces':faces}:
            raise ValueError('Changed full-domain strip input or implementation; use a fresh directory')
    else:
        if any(p.name!='.writer.lock' for p in out.iterdir()):
            raise ValueError('Use an empty directory for the full-domain frame search')
        write(source,{'faces':faces});write(manifest,stamp)
    cmd=[sys.executable,'-B',str(Path(__file__).parent/'strip/full_domain.py'),'--input',str(source),'--out',str(sub),
         '--seconds',str(seconds),'--signed-height','frame']
    process=subprocess.run(cmd,stdout=subprocess.PIPE,text=True)
    if process.returncode not in (0,3):raise ValueError('Full-domain frame solver failed')
    record=json.loads((sub/'result.json').read_text())
    if record['faces_sha256']!=stamp['faces_sha256'] or record['signed_height']!='frame' or not record['frame_cycle_available'] or json.loads((sub/'model.json').read_text()).get('frame_cycle')!=cycle:
        raise ValueError('Unmatched full-domain frame result')
    complete=record['global_search_complete']
    if complete:
        cp=json.loads((sub/'checkpoint.json').read_text())
        if record['status']!='absent' or record['accepted_count']!=0 or cp!=record['checkpoint'] or cp['pending'] or (sub/cp['frontier']).stat().st_size:
            raise ValueError('Nonempty or mismatched full-domain frontier')
    result=dict(status='absent' if complete else 'open',global_search_complete=complete,accepted_count=0 if complete else None,
                reason='Full-domain strip frontier is empty' if complete else record['reason'],
                search_scope='All labeled strip states, with unrestricted frame-cycle transfer',frame_cycle=cycle,
                representative_rule=rule,rule_applied_to_boxes=False,classification_status='provisional',
                independent_certificate_replay=False,full_result_file=str(sub/'result.json'),full_result_sha256=digest(sub/'result.json'),
                checkpoint_sha256=digest(sub/'checkpoint.json') if (sub/'checkpoint.json').is_file() else None,
                manifest_sha256=digest(manifest))
    write(out/'result.json',result)
    return result


def solve_strip(faces,out,rule,*,seconds=0,plan=None):
    p=plan if plan is not None else plan_strip(faces)
    if p is None:return None
    if not p['frame_cycle']:
        return solve_representatives(faces,out,rule,seconds=seconds)
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    with (out/'.writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return full_domain(faces,out,p['frame_cycle'],rule,seconds)


if __name__=='__main__':
    print(json.dumps(discover(json.load(sys.stdin))))
