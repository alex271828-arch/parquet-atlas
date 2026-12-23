"""Compile and cover a two-fold pair over every shared real lift word."""
import argparse
import fcntl
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from time import monotonic

from flint import arb, ctx

HERE=Path(__file__).resolve().parent
HEADERS=HERE.parents[1]/'regular-face-staged-runner-adaptive-v7/native'
VERSION='compact-fold-cover-1'

def atomic(path, data):
    temp=path.with_suffix('.new')
    temp.write_text(json.dumps(data,indent=2)+'\n')
    os.replace(temp,path)

def canonical(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()

@lru_cache
def cot_bounds(n):
    if type(n)!=int or n<3:raise ValueError('polygon size must be >=3')
    with ctx.workprec(192):
        theta=arb.pi()/n
        cot=theta.cos()/theta.sin()
        center=float(cot)
        lo,hi=math.nextafter(center,-math.inf),math.nextafter(center,math.inf)
        if not arb(lo)<cot or not arb(hi)>cot:
            raise ArithmeticError('Could not enclose the polygon coefficient in binary64')
        return lo,hi

def seed_axes(pair):
    axes=pair.get('seed_forced_convex',[pair.get('positive_seeds',False)]*2)
    if len(axes)!=2 or any(type(x)!=bool for x in axes):raise ValueError('Expected two seed convexity flags')
    return axes

def native_model(pair):
    """Sort the arithmetic circuit including dependencies through signed square roots."""
    ops={'+':3,'-':4,'*':5,'/':6}
    nodes=pair['nodes']
    lifts=pair['lift_inputs']
    if len(lifts)>12:raise ValueError('This native kernel allows at most twelve signed lifts per patch')
    if len(pair['residuals'])!=2:raise ValueError('Expected exactly two closure residuals')
    by_name={p['name']:(i,p['radicand']) for i,p in enumerate(lifts)}
    rows=[]; memo={};visiting=set()
    def visit(j):
        if j in memo:return memo[j]
        if j in visiting:raise ValueError('Cyclic lift dependencies')
        visiting.add(j);op,*args=nodes[j]
        a=b=g=0;lo=hi=0.
        if op=='int':
            val=args[0]
            if int(val)!=val or abs(val)>2**53:raise ValueError('Native integer must be binary64-exact')
            kind,lo,hi=0,float(val),float(val)
        elif op=='var':
            key=args[0]
            if key in by_name:
                b,rad=by_name[key];a=visit(rad);g=b+1;kind=7
                if rows[a][3]>=g:raise ValueError('The stored order of signed heights is not triangular')
            elif key.startswith('corner_'):
                n=int(key.removeprefix('corner_'));kind=0;lo,hi=cot_bounds(n)
            else:raise ValueError(f'Unexpected live circuit input {key}. The export must use seed sine/cosine gates.')
        elif op in ('seedcos','seedsin'):
            a=args[0];kind=1 if op=='seedcos' else 2
            if a not in (0,1):raise ValueError('Invalid seed number')
        elif op in ops:
            a,b=(visit(q) for q in args);g=max(rows[a][3],rows[b][3]);kind=ops[op]
        else:raise ValueError(f'Unknown fold gate {op}')
        visiting.remove(j);i=len(rows);memo[j]=i;rows.append((kind,a,b,g,lo,hi))
        return i
    # Sign convention is shared over all folds. A forced positive seed fixes
    # the simultaneous mirror. OR clauses test the two known hinges together.
    guards=[];sign_pairs=[]
    if any(seed_axes(pair)):
        known={(a,b):sn for a,b,co,sn in pair.get('known_folds',[])}
        for e in pair.get('forced_convex_edges',[]):
            if tuple(e) in known:guards.append(visit(known[tuple(e)]))
        for e,f in pair.get('forbidden_reflex_pairs',[]):
            if tuple(e) in known and tuple(f) in known:
                sign_pairs.append([visit(known[tuple(e)]),visit(known[tuple(f)])])
    guards.extend(visit(j) for j in pair.get('positive_nodes',[]))
    outputs=[]
    for a,b in pair['residuals']:
        a,b=visit(a),visit(b)
        outputs.append(len(rows));rows.append((4,a,b,max(rows[a][3],rows[b][3]),0.,0.))
    # Require real heights for the full prefix; even unused heights may constrain it.
    for p in lifts:visit(p['node'])
    axis_mask=sum(int(x)<<i for i,x in enumerate(seed_axes(pair)))
    out=[f'{len(rows)} {len(lifts)} {axis_mask} {outputs[0]} {outputs[1]} {len(guards)} {len(sign_pairs)}']
    out.extend(f'{op} {a} {b} {g} {lo:.17g} {hi:.17g}' for op,a,b,g,lo,hi in rows)
    out.append(' '.join(map(str,guards)))
    out.extend(f'{a} {b}' for a,b in sign_pairs)
    return '\n'.join(out)+'\n'

def build_kernel():
    compiler=os.environ.get('CXX','clang++')
    sources=[HERE/'kernel.cpp',HEADERS/'interval_kernel.hpp',HEADERS/'jet_kernel.hpp']
    flags=['-O2','-std=c++17','-ffp-contract=off','-fno-fast-math']
    digest=hashlib.sha256(b'\0'.join([compiler.encode(),repr(flags).encode()]+[p.read_bytes() for p in sources])).hexdigest()
    target=HERE/'.build'/digest
    target.parent.mkdir(exist_ok=True)
    if not target.is_file():
        with tempfile.TemporaryDirectory(dir=target.parent) as td:
            draft=Path(td)/'kernel'
            subprocess.run([compiler,*flags,'-I',str(HEADERS),str(sources[0]),'-o',str(draft)],check=True)
            os.replace(draft,target)
    return target,digest

def read_roots(path):
    result=[]
    for row in path.read_text().splitlines():
        w,*s=row.split();vals=list(map(float,s))
        if len(vals)!=14:raise ArithmeticError('Malformed native root record')
        result.append(dict(word=int(w),compact_box=[vals[0:2],vals[2:4]],compact_image=[vals[4:6],vals[6:8]],
                           contraction_upper=vals[8],preconditioner=[vals[9:11],vals[11:13]],
                           guards_verified=bool(vals[13])))
    return result

def subset(a,b):
    return all(y[0]<=x[0]<=x[1]<=y[1] for x,y in zip(a,b))

def merge(records,axes,n):
    result=[]
    domain=[[0 if pos else -1,1] for pos in axes]
    for r in records:
        image=r['compact_image']
        target=[[max(x[0],d[0]),min(x[1],d[1])] for x,d in zip(image,domain)]
        if any(a>b for a,b in target):continue
        had=False
        for old in result:
            if old['word']==r['word'] and (subset(image,old['compact_box']) or subset(old['compact_image'],r['compact_box'])):
                had=True;break
        if had:continue
        raw=[]
        for bounds in target:
            t=list(map(Fraction,bounds));raw.append([str(s/(1-s*s)) if abs(s)<1 else None for s in t])
        result.append(dict(r,seed_intervals=raw,lift_signs=[-1 if r['word']&(1<<j) else 1 for j in range(n)],
                           chart_domain_verified=subset(image,domain)))
    return result

def active_frontier(out,state):
    files=[out/file for file in state['held_files']]
    if state.get('frontier'):files.insert(0,out/state['frontier'])
    path=out/f'resumed-{state["generation"]}-{state["depth"]}.tsv'
    with path.open('wb') as dest:
        for f in files:
            with f.open('rb') as source:
                import shutil
                shutil.copyfileobj(source,dest)
    return path

def raw_bounds(bounds):
    return [[None if abs(s)==1 else str(s/(1-s*s)) for s in (Fraction(a),Fraction(b))]
            for a,b in bounds]

def pending_projection(out, max_boxes=64, *, state=None):
    """Outer-cover every checkpointed cell in at most max_boxes dyadic rectangles.

    Projection forgets the lift words. Every pending full-body realization still
    has a seed in the resulting union. Use None for an unbounded rational endpoint.
    """
    if type(max_boxes)!=int or max_boxes<1:raise ValueError('max_boxes must be positive')
    out=Path(out)
    if state is None:state=json.loads((out/'checkpoint.json').read_text())
    # A conservative uniform ancestor grid bounds memory independently of leaf count.
    level=(max_boxes.bit_length()-1)//2
    occupied=set()
    hulls={}
    def enclose(a,b):
        return min(a[0],b[0]),max(a[1],b[1]),min(a[2],b[2]),max(a[3],b[3])
    cell_levels={}
    word_levels={}
    count=0
    for name in ([state['frontier']] if state.get('frontier') else [])+state['held_files']:
        with (out/name).open() as src:
            for row in src:
                fields=row.split(None,4)
                if len(fields)!=5:raise ArithmeticError('Invalid pending cell row')
                d,x,y=map(int,fields[:3]); shift=max(0,d-level)
                key=(d-shift,x>>shift,y>>shift)
                occupied.add(key);count+=1
                scale=1<<(48-d)
                hull=(x*scale,(x+1)*scale,y*scale,(y+1)*scale)
                hulls[key]=enclose(hulls[key],hull) if key in hulls else hull
                cell_levels[d]=cell_levels.get(d,0)+1
                word_levels[d]=word_levels.get(d,0)+int(fields[3])
    if count!=state['pending']+state['held']:raise ArithmeticError('Pending projection count mismatch')
    # Collapse complete quartets; remove descendants of an already occupied ancestor.
    for d in range(level,0,-1):
        parents={(x>>1,y>>1) for k,x,y in occupied if k==d}
        for x,y in parents:
            children={(d,2*x+i,2*y+j) for i in range(2) for j in range(2)}
            if children<=occupied:
                parent=(d-1,x,y)
                occupied.difference_update(children);occupied.add(parent)
                for child in children:
                    hulls[parent]=enclose(hulls[parent],hulls[child]) if parent in hulls else hulls[child]
    rectangles=[]
    for d,x,y in sorted(occupied):
        if any((d-j,x>>j,y>>j) in occupied for j in range(1,d+1)):continue
        axes=state['positive_axes']
        compact=[]
        x0,x1,y0,y1=hulls[d,x,y]
        for lo,hi,pos in ((x0,x1,axes[0]),(y0,y1,axes[1])):
            a,b=Fraction(lo,1<<48),Fraction(hi,1<<48)
            compact.append([a,b] if pos else [2*a-1,2*b-1])
        rectangles.append({'compact_box':[[str(a),str(b)] for a,b in compact],
                           'seed_intervals':raw_bounds(compact)})
    if len(rectangles)>max_boxes:raise ArithmeticError('Pending projection budget exceeded')
    def area(counts):
        return sum((Fraction(v,4**d) for d,v in counts.items()),Fraction(0))
    return dict(rectangles=rectangles,cell_fraction=str(area(cell_levels)),
                word_fraction=str(area(word_levels)/state['sheet_count']),
                pending_cells_by_depth=cell_levels)

def pending_boxes(out,max_boxes=64):
    return pending_projection(out,max_boxes)['rectangles']

def report(pair,out,state):
    records=[r for name in state['root_files'] for r in read_roots(out/name)]
    roots=merge(records,seed_axes(pair),len(pair['lift_inputs']))
    distinct=all(any(a[1]<b[0] or b[1]<a[0] for a,b in zip(r['compact_image'],t['compact_image']))
                 for i,r in enumerate(roots) for t in roots[:i])
    count=state['pending']+state['held']
    result=dict(complete=count==0,pending_cells=count,terminal_cells=state['held'],queued_cells=state['pending'],
                unique_seed_count=(len(roots) if distinct and count==0 and
                    all(r['guards_verified'] and r['chart_domain_verified'] for r in roots) else None),
                search_wall_seconds=state.get('search_wall_seconds'),
                timed_from_generation=state.get('timed_from_generation'),
                model_sha256=state['binding'],kernel_sha256=state['kernel'],faces_sha256=pair.get('faces_sha256'),
                labels=pair.get('labels'),seed_edges=pair['seed_edges'],roots=roots,
                root_enclosures=len(roots),distinct_seed_enclosures=distinct,
                compact_chart='t=s/(1-s^2)',seed_positive_axes=seed_axes(pair),positive_seeds=pair.get('positive_seeds',False),totals=state['totals'],
                scope='Outer cover of shared real fold-pair roots for admissible bodies; candidates require whole-body tests.',
                independent_certificate_replay=False)
    projection=pending_projection(out,state=state)
    result['pending_seed_rectangles']=projection.pop('rectangles')
    result['pending_compact_coverage']=projection
    result['pending_rectangles_cover_all']=True
    result['checkpoint_generation']=state['generation']
    atomic(out/'result.json',result);return result

def search(pair,out,*,depth=20,seconds=0,max_cells=0,resume=True,height_parts=2):
    if not 0<=depth<=48 or not math.isfinite(seconds) or seconds<0 or max_cells<0 or height_parts<1:
        raise ValueError('Invalid cover configuration')
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    with (out/'.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as exc:raise RuntimeError(f'Cover already running in {out}') from exc
        data=native_model(pair)
        binding=canonical(dict(model=data,seed_edges=pair['seed_edges'],labels=pair.get('labels'),
                               faces_sha256=pair.get('faces_sha256'),positive_seeds=pair.get('positive_seeds',False),
                               version=VERSION,height_parts=height_parts))
        exe,kernel=build_kernel();statepath=out/'checkpoint.json'
        if statepath.is_file():
            if not resume:raise ValueError('Use a fresh output directory')
            state=json.loads(statepath.read_text())
            if (state['binding'],state['kernel'])!=(binding,kernel):raise ValueError('Cover input or kernel changed; use a fresh directory')
            if depth<state['depth']:raise ValueError('Cannot lower the depth of an existing cover')
            if depth>state['depth'] and state['held']:
                path=active_frontier(out,state);state['pending']+=state['held'];state['frontier']=path.name
                state['held_files']=[];state['held']=0
            state['depth']=depth
        else:
            words=1<<len(pair['lift_inputs'])
            start_words=sorted(range(words),key=lambda w:f'{w:0{len(pair["lift_inputs"])}b}'[::-1])
            (out/'frontier-0.tsv').write_text(f'0 0 0 {words} '+' '.join(map(str,start_words))+'\n')
            state=dict(binding=binding,kernel=kernel,depth=depth,pending=1,held=0,frontier='frontier-0.tsv',
                       root_files=[],held_files=[],generation=0,totals={},timed_from_generation=0,search_wall_seconds=0.)
        if 'timed_from_generation' not in state:
            state['timed_from_generation']=None if 'search_wall_seconds' in state else state['generation']
        state['positive_axes']=seed_axes(pair)
        state['sheet_count']=1<<len(pair['lift_inputs'])
        (out/'model.txt').write_text(data)
        atomic(statepath,state)
        used=0;start=monotonic()
        while state['pending'] and (not max_cells or used<max_cells):
            remaining=seconds-(monotonic()-start) if seconds else 30.
            if remaining<=0:break
            n=state['generation']+1
            frontier=f'frontier-{n}.tsv';held=f'held-{n}.tsv';roots=f'roots-{n}.tsv';stats=f'counters-{n}.json'
            inp=out/state['frontier']
            chunk_start=monotonic()
            subprocess.run([str(exe),str(out/'model.txt'),str(depth),str(min(30.,remaining)),
                            str(max_cells-used if max_cells else 0),str(inp),str(out/frontier),str(out/held),str(out/roots),
                            str(out/stats),str(height_parts)],check=True)
            state['search_wall_seconds']=state.get('search_wall_seconds',0.)+monotonic()-chunk_start
            cnt=json.loads((out/stats).read_text())
            if cnt['visited']!=cnt['resolved_cells']+cnt['split']+cnt['held'] or state['pending']+4*cnt['split']-cnt['visited']!=cnt['frontier']:
                raise ArithmeticError('Native cover conservation failed')
            state['generation']=n;state['pending']=cnt['frontier'];state['frontier']=frontier
            state['held']+=cnt['held'];used+=cnt['visited']
            if cnt['held']:state['held_files'].append(held)
            if cnt['isolations']+cnt['expanded_isolations']:state['root_files'].append(roots)
            for key,val in cnt.items():
                if key!='frontier':state['totals'][key]=state['totals'].get(key,0)+val
            atomic(statepath,state)
            if not cnt['visited']:break
        return report(pair,out,state)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pair',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--depth',type=int,default=20);p.add_argument('--seconds',type=float,default=0);p.add_argument('--max-cells',type=int,default=0)
    p.add_argument('--height-parts',type=int,default=2)
    a=p.parse_args();result=search(json.loads(a.pair.read_text()),a.out,depth=a.depth,seconds=a.seconds,
                                 max_cells=a.max_cells,height_parts=a.height_parts)
    print(json.dumps({k:v for k,v in result.items() if k!='roots'},indent=2))
    return 0 if result['complete'] else 3

if __name__=='__main__':raise SystemExit(main())
