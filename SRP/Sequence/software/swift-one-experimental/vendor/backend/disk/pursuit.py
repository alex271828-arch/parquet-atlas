"""Generate, measure and resume competing systems of necessary fold equations."""
import argparse
import hashlib
import json
import importlib.util
from pathlib import Path
from time import monotonic
from types import SimpleNamespace

import numpy as np
from flint import ctx

from canonical import canonicalize
from catalogue import batch, chart_id, metrics, stages
from compile import Unsupported, library, register
from continuation_policy import continuation
spec=importlib.util.spec_from_file_location('native_disk_search',Path(__file__).with_name('search.py'))
native=importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)
screen,search=native.screen,native.search

CHILDREN=np.array([[0,0],[0,1],[1,0],[1,1]],np.uint64)


def save(path,value):
    tmp=path.with_suffix('.writing')
    tmp.write_text(json.dumps(value,indent=2)+'\n')
    tmp.replace(path)


def probe(lib,program,workers):
    """A reproducible weighted sample of a tree; never used as a proof frontier."""
    rng=np.random.default_rng(31231)
    rows=np.array([[a,b,0,0,1] for a in (0,1) for b in (0,1)],np.uint64)
    weights=1.;time_cost=0.;checked=0;observed=[]
    for depth in range(1,13):
        if len(rows)>24:
            weights*=len(rows)/24
            rows=rows[rng.choice(len(rows),24,replace=False)]
        rows=np.repeat(rows,4,axis=0)
        rows[:,2:4]=2*rows[:,2:4]+np.tile(CHILDREN,(len(rows)//4,1))
        start=monotonic();screen(lib,program,rows,depth,workers)
        checked+=len(rows);time_cost+=monotonic()-start
        rows=rows[rows[:,4]!=0]
        observed.append(weights*len(rows))
        if not len(rows):break
    # Cost to reach the pilot depth plus a three-level extrapolation. A zero
    # in a sampled tree only promotes this plan to a full-domain trial.
    work=4*(4+sum(observed[:-1]))
    b=1 if len(observed)<4 or not observed[-4] else (observed[-1]/observed[-4])**(1/3)
    forecast=work+4*observed[-1]*sum(min(4,b)**k for k in range(3))
    return dict(depth=len(observed),estimated_cells=observed[-1],branching=b,
                seconds_per_cell=time_cost/max(1,checked),forecast_seconds=forecast*time_cost/max(1,checked))


def merit(row):
    if not row['calls']:
        m=row['structure']
        width=m['pair_dependency_width'] if m['pair_dependency_width'] is not None else m['total_lifts']
        return row['pilot']['forecast_seconds']*(1+.04*width)*(1.5 if m['hall_rank']<2 else 1)
    # A flat survivor count is evidence for trying another representation.
    # Rank the waves of unresolved work; fairness below is independent of rank.
    return row['projected_work']*(1+row['calls'])**1.5


def diagnostic(history):
    levels=[h for h in history if not h.get('untested_children',0)]
    last=levels[-1]
    first=levels[max(0,len(levels)-4)]
    b=(last['cells']/max(1,first['cells']))**(1/max(1,last['depth']-first['depth']))
    recent=history[-1]
    seconds_per_child=recent['seconds']/max(1,recent.get('checked_cells',0))
    pending=recent.get('untested_children',0)
    projected=seconds_per_child*(pending+4*last['cells']*sum(min(b,4)**k for k in range(4)))
    trend=('untested tail' if pending else 'empty' if not last['cells'] else
           'growing' if b>1.25 else 'plateau' if b>=0.8 else 'contracting')
    return b,trend,max(.01,projected)


class Complete(Exception):pass

def turn(source,out,workers):
    try:return _turn(source,out,workers)
    except Complete:return "complete"


def _turn(source,out,workers):
    raw=source.read_bytes();key=hashlib.sha256(raw).hexdigest()
    fs,_,_=canonicalize(json.loads(raw)['faces'])
    out.mkdir(parents=True,exist_ok=True);directory=out/'plans';directory.mkdir(exist_ok=True)
    statefile=out/'queue.json'; specs=stages(fs)
    if statefile.exists():
        st=json.loads(statefile.read_bytes())
        if st['input']!=key:raise ValueError('Equation queue belongs to another input')
    else:
        st=dict(input=key,turn=0,position=0,cursors={},done=[],seen={},sweep_end=0,sweep_index=0)
    from checkpoint_compatibility import conditioning_identity as implementation_identity
    implementation=implementation_identity()
    policy=native.fallback_identity()
    for row in st['seen'].values():
        if row['status']=='conditioning hold' and row.get('conditioning_implementation')!=implementation:
            row['status']='ready'  # A changed method gets another bounded diagnostic.
        if row['status']=='native limit' and row.get('fallback_policy')!=policy:
            row['status']='ready'  # Rescreen the saved capped frontier once under new fallbacks.
    lib,_=library(out/'native')
    # Alternate a productive whole-chart page with a fair round of *all*
    # families. Empty DFS pages advance their persistent combinatorial cursor.
    t=st['turn']
    def trial(identity,allowance=None):
        row=st['seen'][identity];chart=out/'charts'/identity
        # Quanta grow for revisited systems; an exhausted native depth/space
        # cap retires that representation only. The independent exact lane persists.
        args=SimpleNamespace(input=source,out=chart,workers=workers,canonical_order=True,
                            candidate=directory/(identity+'.json'),shared_native=out/'native',
                            seconds=allowance if allowance is not None else min(60,1.5*2**min(row['calls'],6)),depth=28,max_rows=250000,
                            resume=(chart/'run.json').is_file())
        search(args,wider=True)
        ledger=json.loads((chart/'run.json').read_bytes());h=ledger['history'][-1]
        b,trend,projected=diagnostic(ledger['history'])
        row.update(calls=row['calls']+1,fallback_policy=policy,depth=h['depth'],remaining=h['cells'],branching=b,
                   trend=trend,projected_work=projected,coverage_seconds=ledger['elapsed'])
        if ledger['global_search_complete']:
            if h['cells'] or h.get('untested_children'):raise ArithmeticError('Incomplete winning frontier')
            row['status']='empty'
            save(statefile,st)
            save(out/'result.json',dict(complete=True,realizations=[],route='automatic equation search',
                 reason='A face-derived construction exhausted its complete signed hinge domain.',
                 winner=identity,evidence=['queue.json','plans/'+identity+'.json','charts/'+identity+'/run.json',
                                           'charts/'+identity+'/equations.json']))
            from patterns import remember
            remember(json.loads((directory/(identity+'.json')).read_text()))
            raise Complete
        if native.retained_hold(chart,key) is not None:
            row.update(status='conditioning hold',conditioning_implementation=implementation)
        elif not h.get('untested_children') and (h['depth']>=28 or h['cells']>args.max_rows):
            row['status']='native limit'
        save(statefile,st)

    early_trials=0
    def page(stage,limit,work):
        nonlocal early_trials
        name=str(stage)
        if stage in st['done']:return
        plans,cursor=batch(fs,stage,st['cursors'].get(name),limit=limit,work=work)
        for p in plans:
            identity=chart_id(p)
            if identity in st['seen']:continue
            with ctx.workprec(160):
                try:program,_=register(lib,p,tracked=0)
                except Unsupported:
                    st['seen'][identity]=dict(status='unsupported')
                    continue
            structure=metrics(p)
            pilot=probe(lib,program,workers)
            save(directory/(identity+'.json'),p)
            st['seen'][identity]=dict(status='ready',calls=0,stage=stage,structure=structure,pilot=pilot)
            save(statefile,st)
            if pilot['estimated_cells']==0 and early_trials<2:
                early_trials+=1
                trial(identity,2.0)
        st['cursors'][name]=cursor
        if cursor is None:st['done'].append(stage)
        save(statefile,st)
    if not st.get('patterns_tried'):
        from patterns import hints,rebuild
        st['patterns_tried']=True
        save(statefile,st)
        admitted={False:0,True:0}
        for hint in hints():
            patch=hint.get("kind")=="patch"
            if admitted[patch]>=4:continue
            for p in rebuild(fs,hint):
                identity=chart_id(p)
                if identity in st['seen']:continue
                with ctx.workprec(160):
                    try:program,_=register(lib,p,tracked=0)
                    except Unsupported:continue
                pilot=probe(lib,program,workers)
                save(directory/(identity+'.json'),p)
                st['seen'][identity]=dict(status='ready',calls=0,stage='patch-pattern' if patch else 'pattern',structure=metrics(p),pilot=pilot)
                save(statefile,st)
                trial(identity,2.0)
                admitted[patch]+=1
                if admitted[patch]>=4:break
    if len(set().union(*fs))<=64:
        page(t%2,6,128)
        for _ in range(min(8,len(specs))):
            stage=st['position']%len(specs);st['position']+=1
            page(stage,3,512)
    else:st['done']=list(range(len(specs)))
    eligible=lambda r:r['status']=='ready'
    pool=[i for i,r in st['seen'].items() if eligible(r)]
    todo=[]
    if pool:
        # Complete each finite sweep before adding newly discovered plans
        # to the next. This gives every admitted chart an eventual turn.
        order=list(st['seen'])
        if st['sweep_index']>=st['sweep_end']:
            st['sweep_end']=len(order);st['sweep_index']=0
        fair=None
        while st['sweep_index']<st['sweep_end']:
            i=order[st['sweep_index']];st['sweep_index']+=1
            if eligible(st['seen'][i]):fair=i;break
        best=min(pool,key=lambda i:(merit(st['seen'][i]),i))
        todo=[best]
        if fair and fair!=best:todo.append(fair)
    for identity in todo:trial(identity)
    st['turn']+=1
    save(statefile,st)
    end=len(st['done'])==len(specs) and not any(eligible(r) for r in st['seen'].values())
    save(out/'result.json',dict(complete=False,route='automatic equation search',realizations=[],
         reason='Catalogue reached native limits or conditioning holds' if end else 'Unresolved constructions remain',
         exhausted=end,continuation=continuation(['exhausted' if end else 'time_slice']),
         turn=st['turn'],proposals=len(st['seen']),evidence=['queue.json']))
    return 'exhausted' if end else 'open'


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('input',type=Path);parser.add_argument('out',type=Path)
    parser.add_argument('--workers',type=int,default=1)
    a=parser.parse_args()
    turn(a.input,a.out,a.workers)
