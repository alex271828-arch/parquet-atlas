"""Run small rank checks without starting a geometric search or reading earlier results."""
from hashlib import sha256
from itertools import islice
import importlib.util,json,sys
from pathlib import Path
from . import panels,panel_rank,square_rank
from .rank import witnesses,variables,classify_pairs,Irregular
HERE=Path(__file__).resolve().parent;ENGINE=HERE.parent


def programs():
    # Isolate the disk research modules from the generic planner's modules
    # bearing the same historical names.
    sys.path.insert(0,str(ENGINE/'disk'))
    from plans import api,complete_plans
    spec=importlib.util.spec_from_file_location('_selection_disksearch',ENGINE/'disk/search.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return api,complete_plans,mod.whole_plans


def run(inp,output):
    candidates={}
    api,disks,whole=programs()
    raw=inp.read_bytes();fs=json.loads(raw)['faces']
    for i,(plan,g,links) in enumerate(islice(disks(fs),3)):
        c=api.disk_model(plan['disk_faces'],links,plan['schedule'])
        r=witnesses(c,seconds=1)
        r['disk_to_input_labels']=plan['disk_to_input_labels'];candidates[f'disk_{i}']=r
    oct_raw=(ENGINE/'examples/octahedron.json').read_bytes()
    octa=json.loads(oct_raw)['faces']
    for name,shape in [('octahedron',octa),('octahedron_relabelled',[[[3,5,2,1,0,4][v] for v in f] for f in reversed(octa)])]:
        plan,g,links=next(whole(shape));c=api.disk_model(plan['disk_faces'],links,plan['schedule'])
        r=witnesses(c,seconds=1)
        if not r['witnesses']:raise ValueError('Lost regular two-fold witness: '+name)
        candidates[name]=r
    c=panels.plans(fs)[0];candidates['shared_panel']=panel_rank.witnesses(fs,c,seconds=3)
    candidates['square']=square_rank.witness(fs,seconds=2)
    assert candidates['square']['status']=='witness'
    vs=sorted(set().union(*map(set,fs)));n=len(vs);labels={v:(7*i+4)%n for i,v in enumerate(vs)}
    assert len(set(labels.values()))==n
    relabeled=[[labels[v] for v in f] for f in reversed(fs)]
    candidates['square_relabelled']=square_rank.witness(relabeled,seconds=2)
    assert candidates['square_relabelled']['status']=='witness'
    # Repeated bar residuals and an exact zero-height lift must not incur a
    # positive rank assertion or remove a possible placement.
    x,y=variables(0,0)
    if classify_pairs({'first':x+y,'copy':2*(x+y)}):raise AssertionError('Proportional residuals')
    try:x.sqrt()
    except Irregular:pass
    else:raise AssertionError('Differentiated at a zero radicand')
    reg={'seed_edges':[[0,1],[1,2]],'nodes':[['int',0],['var','height3'],['seedcos',0],['seedsin',1]],
         'heights':[{'node':1,'radicand':0}], 'assertions':[],
         'closures':[dict(kind='joining_distance',edge=[0,3],lhs=2,rhs=0),dict(kind='joining_distance',edge=[1,3],lhs=3,rhs=0)]}
    bad=witnesses(reg,samples=1,max_words=2,chart_samples=[((0,0),(1,1))])
    if bad['witnesses'] or not bad['unwitnessed']:raise AssertionError('Bad rank on singular sample')
    result=dict(input_sha256=sha256(raw).hexdigest(),octahedron_sha256=sha256(oct_raw).hexdigest(),formula='original signed squared-distance residuals; no norm substitution on the disk DAGs',
                candidates=candidates,singular_control=bad,proportional_control='unwitnessed',search_performed=False)
    with output.open('x') as f:json.dump(result,f,indent=2)
    return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('faces',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();d=run(a.faces,a.out);print('regular witnesses',
        {k:len(q.get('witnesses',[])) if k not in ('square','square_relabelled') else q['status'] for k,q in d['candidates'].items()})
