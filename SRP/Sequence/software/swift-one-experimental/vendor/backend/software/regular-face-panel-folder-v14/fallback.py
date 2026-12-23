"""Unseeded whole-body fallback for combinatorics outside the current spatial chart."""
import json
from pathlib import Path
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
V13=HERE.parent/'regular-face-panel-folder-v13'


def general(faces,out,seconds=0):
    sys.path.insert(0,str(V13))
    from schedule import make_schedule
    from compiler import compile_system, equation_text
    from roots import enumerate_roots
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    start=monotonic()
    def remaining():
        return max(.000001,seconds-(monotonic()-start)) if seconds else 0
    def write(name,obj):
        p=out/name;temp=p.with_suffix('.new')
        temp.write_text(json.dumps(obj,indent=2)+'\n');temp.replace(p)
    plan=make_schedule(faces)
    write('schedule.json',plan)
    if not plan['complete']:
        # With no finite geometric walk, use the unrestricted exact regular-face model.
        import schedule
        sys.path.insert(0,str(schedule.V12/'assembly'))
        from body import assemble_unconditioned
        return assemble_unconditioned(faces,out/'whole-body',seconds=remaining())
    model=compile_system(faces,plan)
    write('closure-model.json',model);(out/'equations.txt').write_text(equation_text(model))
    reduction=None
    if len(model['seed_edges'])==1:
        from univariate import reduce_seeds
        reduction=reduce_seeds(model,out/'univariate',seconds=min(30,remaining()) if seconds else 30)
    elif len(model['seed_edges'])==2:
        from twofold import reduce_grid
        reduction=reduce_grid(model,out/'twofold',seconds=min(30,remaining()) if seconds else 30)
    if reduction and reduction.get('status')!='finite':
        reduction=None
    return enumerate_roots(faces,model,out/'roots',seconds=remaining(),seed_reduction=reduction)
