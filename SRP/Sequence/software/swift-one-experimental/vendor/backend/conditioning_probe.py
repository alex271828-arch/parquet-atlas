"""Bounded work-selection probe; never an exclusion or realization verdict.

Reuse the production compiler's unchanged Arb evaluator. Only a persistent,
narrow frontier with an identified unresolved division can be parked. Every
saved cell and sign bit remains in its original ledger/frontier. A sample is
not a proof about the other cells; parking merely chooses another route.
"""
from functools import lru_cache
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
from time import monotonic

ROOT=Path(__file__).resolve().parent
MIN_DEPTH=18
POLICY='native-pivot-work-selection-1'


def digest(path):return sha256(path.read_bytes()).hexdigest()


def eligible(history):
    """Two completed levels without frontier contraction; broad boxes wait."""
    if len(history)<3:return False
    a,b,c=history[-3:]
    return (c['depth']>=MIN_DEPTH and all(not h.get('untested_children') for h in (a,b,c))
            and b['depth']==a['depth']+1 and c['depth']==b['depth']+1
            and 0<a['cells']<=b['cells']<=c['cells']
            and a['words']<=b['words']<=c['words'])


@lru_cache(maxsize=1)
def evaluator():
    path=ROOT/'batch/terminal/uniqueness.py'
    spec=importlib.util.spec_from_file_location('conditioning_arb_evaluator',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def failure_id(message):
    prefixes=('contact denominator meets zero at move ',
              'nonpositive or unresolved Gram denominator at lift ')
    return message if any(message.startswith(p) for p in prefixes) else None


def sign_samples(lifts,tracked,mask):
    words=[]
    for bit in [b for b in range(1<<tracked) if mask&(1<<b)][:2]:
        prefix=tuple(1 if bit&(1<<h) else -1 for h in range(tracked))
        for tail in (-1,1):
            word=prefix+(tail,)*(lifts-tracked)
            if word not in words:words.append(word)
    return words


def probe(plan,rows,depth,tracked,seconds=1.0):
    """A small diagnostic sample at two precisions, with no verdict uptake."""
    start=monotonic()
    if plan.get('fixed_points') is not None:
        return dict(status='unsupported',reason='Fixed-point rigid-region moves are not supported by this probe')
    m=evaluator();rec=m.Recorder()
    try:
        with m.ctx.workprec(160):m.register(rec,dict(plan),tracked=0)
    except (ValueError,AttributeError,KeyError):
        return dict(status='unsupported',reason='Construction is outside the shared Arb evaluator')
    lifts=sum(move[0][0]==4 for move in rec.moves)
    if lifts<tracked:return dict(status='unsupported',reason='Sign indices differ')
    samples=sorted({0,len(rows)//3,2*len(rows)//3,len(rows)-1}) if len(rows) else []
    observed=[];bottleneck=None
    for index in samples:
        row=rows[index];word_set=sign_samples(lifts,tracked,int(row[4]))
        if not word_set:return dict(status='inconclusive',reason='No signed diagnostic sample')
        for word in word_set:
            same=[]
            for precision in (80,160):
                if monotonic()-start>=seconds:
                    return dict(status='inconclusive',reason='Diagnostic allowance reached')
                with m.ctx.workprec(precision):
                    bounds=[(m.arb(2*int(k))/(1<<depth)-1,m.arb(2*(int(k)+1))/(1<<depth)-1) for k in row[2:4]]
                    try:m.evaluation(rec,tuple(map(int,row[:2])),bounds,word)
                    except m.Open as exc:reason=failure_id(str(exc))
                    except m.Empty:reason=None  # No exclusion from a diagnostic call.
                    else:reason=None           # No existence or uniqueness verdict either.
                if reason is None:
                    return dict(status='inconclusive',reason='Samples do not share an unresolved geometric denominator')
                same.append(reason)
            if same[0]!=same[1] or (bottleneck is not None and bottleneck!=same[0]):
                return dict(status='inconclusive',reason='Diagnostic bottlenecks differ')
            bottleneck=same[0];observed.append(dict(row=index,signs=list(word),reason=bottleneck))
    return dict(status='conditioning-hold' if observed else 'inconclusive',reason=bottleneck,
                precisions=[80,160],samples=observed,seconds=monotonic()-start,
                qualification='Work selection from representative samples only; all saved cells and signs retained.')


def retained_hold(directory,input_sha256):
    """An unrecognized/stale sidecar cannot supply a verdict or suppress work."""
    from checkpoint_compatibility import (software_identity, conditioning_identity as implementation_identity, conditioning_probe_identity)
    identity=software_identity();directory=Path(directory);path=directory/'conditioning-hold.json'
    if not path.is_file():return None
    try:
        hold=json.loads(path.read_bytes());ledger=json.loads((directory/'run.json').read_bytes())
        if (hold.get('policy')!=POLICY or hold.get('status')!='conditioning-hold'
                or hold.get('input_sha256')!=input_sha256 or hold.get('program_sha256')!=identity
                or hold.get('implementation_identity')!=implementation_identity()
                or hold.get('probe_sha256')!=conditioning_probe_identity()
                or hold.get('ledger_sha256')!=digest(directory/'run.json')
                or hold.get('plan_sha256')!=digest(directory/'plan.json')
                or ledger.get('faces_sha256')!=input_sha256 or ledger.get('global_search_complete') is not False
                or not ledger.get('history') or ledger['history'][-1]['cells']<=0):return None
        frontier=directory/ledger['frontier']
        if not frontier.resolve().is_relative_to(directory.resolve()):return None
        if hold.get('frontier_sha256')!=ledger['frontier_sha256'] or digest(frontier)!=hold['frontier_sha256']:return None
        return hold
    except (ValueError,KeyError,TypeError,OSError):return None


def consider(directory,input_sha256,plan,rows,history,tracked):
    if not eligible(history):return None
    diagnostic=probe(plan,rows,history[-1]['depth'],tracked)
    if diagnostic['status']!='conditioning-hold':return None
    from checkpoint_compatibility import (software_identity, conditioning_identity as implementation_identity, conditioning_probe_identity)
    directory=Path(directory);ledger=json.loads((directory/'run.json').read_bytes())
    hold=dict(policy=POLICY,status='conditioning-hold',input_sha256=input_sha256,
              program_sha256=software_identity(),implementation_identity=implementation_identity(),probe_sha256=conditioning_probe_identity(),
              ledger_sha256=digest(directory/'run.json'),plan_sha256=digest(directory/'plan.json'),
              frontier_sha256=ledger['frontier_sha256'],diagnostic=diagnostic,
              global_search_complete=False,retained_cells=len(rows),reason='Unresolved geometric denominator; try another construction')
    path=directory/'conditioning-hold.json';temporary=path.with_suffix('.tmp')
    temporary.write_text(json.dumps(hold,indent=2)+'\n');temporary.replace(path)
    return hold
