"""Cover both fold circles, using fixed-face reflection and hashed per-quadrant frontiers."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from uuid import uuid4
from geometric import build

_built = {}

def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def write(path,obj):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2)+'\n')
    tmp.replace(path)


def run(args):
    plan=json.loads(args.plan.read_text())
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    run_key=(out,sha(args.plan),build)
    if run_key not in _built:
        with TemporaryDirectory(dir=out,prefix='.building-') as directory:
            work=Path(directory)
            exe,key=build(plan['disk_faces'],plan,work,height_limit=7)
            for cp in out.glob('c*-q*/state.json'):
                if json.loads(cp.read_text())['key']!=key:
                    raise ValueError('Native program changed. Prior checkpoints are preserved.')
            for name in ('model.cpp','model.json'):
                (work/name).replace(out/name)
            _built[run_key]=(exe,key)
    exe,key=_built[run_key]
    model=json.loads((out/'model.json').read_text())
    if model['placed']!=list(range(len(plan['disk_vertices']))):
        raise ValueError('The signed disk cover truncated its construction.')
    bits=(1<<(1<<len(model['sign_vertices'])))-1
    env={k:v for k,v in os.environ.items() if not k.startswith('GEOMETRIC_')}
    imported={}
    if args.seed:
        receipt=json.loads((args.seed/'source.json').read_text())
        if receipt['plan_sha256']!=sha(args.plan):raise ValueError('Different imported fold chart')
        imported={row['shard']:row for row in receipt['parts']}

    def task(job):
        chart,y=job;name=f'c{chart}-q1{y}';base=out/name;base.mkdir(exist_ok=True)
        cp=base/'state.json'
        old=json.loads(cp.read_text()) if cp.exists() else None
        if old is not None:
            inp=base/old['frontier'];prior=old['pending']
            if old['key']!=key or sha(inp)!=old['frontier_sha256']:
                raise ValueError('Program or committed frontier changed.')
            if old['complete'] or (not old['interrupted'] and old['depth']>=args.depth):
                return old
        elif imported:
            row=imported[name];inp=args.seed/(name+'.cells');prior=row['count']
            if sha(inp)!=row['snapshot_sha256']:raise ValueError('Imported frontier changed.')
        else:
            inp=base/'initial.cells'
            inp.write_text(f'{chart} 1 1 {y} {bits & (2**64-1)} {bits>>64}\n')
            prior=1
        if old is None:
            first=imported.get(name,{}).get('shallowest_level') or 1
            level=min(max(8,first),args.depth)
        elif old['interrupted']:
            level=min(old['depth'],args.depth)
        else:
            level=min(old['depth']+2,args.depth)
        f=base/(uuid4().hex+'.cells')
        proc=subprocess.run([exe,inp,f,str(level),str(args.seconds),str(args.jets)],
                            check=True,text=True,stdout=subprocess.PIPE,env=env)
        ck=json.loads(proc.stdout)
        if (ck['initial']!=prior or ck['known_root_boxes'] or ck['initial']+3*ck['split']!=ck['pending']+ck['excluded'] or
            ck['complete']!=(ck['pending']==0) or (ck['pending'] and not f.stat().st_size)):
            raise ArithmeticError('Incomplete cover accounting')
        stage=f.with_suffix('.json')
        ck.update(depth=level,key=key,source_chart=chart,source_quadrant=[1,y],
                  frontier=f.name,frontier_sha256=sha(f),input_file=str(inp),input_sha256=sha(inp),
                  stage=stage.name,previous_stage=old['stage'] if old else None,roots_sha256=None)
        write(stage,ck);write(cp,ck)
        print(name,ck['pending'],round(ck['pending_fraction'],8),round(ck['seconds'],2),flush=True)
        return ck

    jobs=[(c,y) for c in range(4) for y in range(2)]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        parts=list(pool.map(task,jobs))
    report=dict(complete=all(p['complete'] for p in parts),pending=sum(p['pending'] for p in parts),
                pending_fraction=2*sum(p['pending_fraction'] for p in parts),parts=parts,source_quadrants=16,
                computed_quadrants=8,reflection_equivalence=True,plan_sha256=sha(args.plan),parameter_model_key=key,
                reflected_quadrants=[dict(source=[c,1,y],image=[c,0,1-y]) for c,y in jobs],
                source_scope='Properly embedded whole bodies represented on the two fold circles')
    write(out/'run.json',report)
    return report
