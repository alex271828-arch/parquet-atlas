"""Run one original paired-fold quadrant. A separate worker fixes its second-fold sign."""
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from paired.cover.search import enumerate_pairs, read
from paired.cover.resume import resume_pairs


def run_chart(faces, selection, out, depth, seconds):
    automatic=depth is None
    depth=30 if automatic else depth
    base = out/'cover'
    stages = sorted(out.glob('cover-stage-*'),key=lambda p:int(p.name.rsplit('-',1)[-1]))
    parent = stages[-1] if stages else base
    cached = (parent/'result.json').is_file()
    if not cached:
        result = enumerate_pairs(faces,selection,base,depth=depth,seconds=seconds)
        parent=base
    else:
        from paired.cover.search import certificate_identity
        result=read(parent/'result.json')
        if result['identity']!=certificate_identity(faces,selection):
            raise ValueError('Prior signed chart differs in geometry or input')
    if cached and not result['global_search_complete'] and result['unresolved_source_cells']:
        target=out/f'cover-stage-{len(stages)+1}'
        old=result['base_cover']
        low,high=old['pending_levels']
        if not automatic and high>depth:
            raise ValueError('The saved paired frontier is deeper than the requested --depth')
        if automatic:depth=max(depth,old['deepest'],high)
        if low==high==depth:
            if automatic and depth<48:
                depth+=1
            elif not old.get('unvisited',0) and not any(row.get('reason')=='time allowance on endgame'
                                                         for row in result['clusters']):
                return parent/'result.json'
        result=resume_pairs(faces,selection,parent,target,depth=depth,seconds=seconds)
        parent=target
    return parent/'result.json'


if __name__=='__main__':
    q=json.load(sys.stdin)
    path=run_chart(q['faces'],q['selection'],Path(q['out']),q['depth'],q['seconds'])
    print(json.dumps(str(path)))
