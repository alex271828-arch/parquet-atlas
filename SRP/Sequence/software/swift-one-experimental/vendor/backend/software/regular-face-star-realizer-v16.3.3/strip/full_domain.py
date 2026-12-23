"""Use the inherited full-domain stage driver for a verified cycle of strip frames."""
import copy
import json
from pathlib import Path
from time import monotonic
import sys

HERE=Path(__file__).resolve().parent
V14=HERE.parents[1]/'regular-face-panel-folder-v14/experiments/C37-strip'
sys.path.insert(0,str(V14))
import solve as engine
sys.path.append(str(HERE.parent))
from mixed_strip import MixedCompiler
from strip import cycle, terminal
from strip_backend import sources


def compile_star(faces,compiler):
    if len({v for f in faces for v in f})>64:raise ValueError('More than 64 native slots')
    if any(len(f) not in (3,5) for f in faces):compiler=MixedCompiler(compiler)
    model=compiler.compile(faces)
    if model['core']!=sorted({v for f in engine.STENCIL for v in f}):
        raise ValueError('Native strip incidences failed')
    plan=cycle.recognize(engine,faces,model)
    if not plan:raise ValueError('Missing verified frame cycle')
    model['frame_cycle']=plan
    context['steps']=len(model['steps'])
    files=sources(engine,compiler,faces,model,None,cycle=plan)
    # Give the frame filter another turn after one parent and four children per input on average.
    native_loop=' while(!todo.empty()){\n'
    files['cover.cpp']=engine.replace_once(files['cover.cpp'],native_loop,
                          native_loop+'  if(use_transfer && visits/5>=initial)break;\n')
    mapped={tuple(g[v] for v in engine.FOLD_SLOTS) for g in engine.face_maps(model['faces'])}
    with engine.ctx.workprec(192): bounds=len(engine.link_ranges(model['faces']))
    return files,len(model['steps']),len(mapped),bounds


context={}
original_solve,original_write=engine.solve,engine.write


def write_result(path,value):
    if path.name.endswith('-commit.json') and 'steps' in context:
        if value['depth']==44 and value['limit']==context['steps']:
            counts=json.loads((path.parent/f"stage-{value['stage']:04d}.json").read_text())
            terminal.record(value,context['previous'],counts,context['steps'],value.get('levels',{}),
                            frame=True,seconds=context['allowance'])
            terminal.ledger(path.parent,value,save=True)
        context['previous']=value
    if 'five_cycle_available' in value:
        value['frame_cycle_available']=value.pop('five_cycle_available')
        if context.get('hold') and value.get('status')=='planned':
            value.update(status='open',reason=context['hold'])
        elif value.get('status')=='open':
            reason=terminal.reason(value.get('checkpoint'),frame=True,seconds=context['allowance'])
            if reason:value['reason']=reason
            elif value.get('reason')=='Native resolution limit reached with surviving cells':
                value['reason']='Further native or frame work remains at the current resolution'
    original_write(path,value)


def solve(faces,out,args):
    # The v14 driver can stop after a single unchanged chunk. Keep its complete
    # input, manifest and checkpoint validation even when returning a cached OPEN.
    path=out/'checkpoint.json'
    cp=json.loads(path.read_bytes()) if path.is_file() else None
    terminal.ledger(out,cp)
    hold=terminal.reason(cp,frame=True,seconds=args.seconds) if not args.plan_only else None
    context.update(previous=cp,allowance=args.seconds,hold=hold)
    control=copy.copy(args)
    if hold:control.plan_only=True
    deadline=monotonic()+args.seconds if args.seconds else None
    while True:
        result=original_solve(faces,out,control)
        state=(result.get('checkpoint') or {}).get('cap',{})
        if (result.get('reason')!='Further native or frame work remains at the current resolution'
                or not state or state['no_visits']):return result
        if deadline:
            control.seconds=deadline-monotonic()
            if control.seconds<=0:return result


if __name__=='__main__':
    engine.solve=solve
    engine.write=write_result
    engine.compile_inputs=compile_star
    engine.filter_complete_frontier=lambda *args:cycle.filter_frontier(engine,*args)
    raise SystemExit(engine.main())
