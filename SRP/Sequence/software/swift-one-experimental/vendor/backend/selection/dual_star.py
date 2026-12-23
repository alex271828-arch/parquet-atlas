"""Algebraic glue equations for independent one-fold stars that share two vertices."""
import argparse
import ctypes
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

from flint import arb,ctx

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from folder import normalized
from selection.competition import ARM,run
from crosschart.tail import affine,compiler,constant,expr
from contact_engine import dependencies
from continuation_policy import continuation

HEADER=Path(__file__).with_name('pinned_rotation.hpp')

def nearby(face,v):
    k=face.index(v)
    return face[k-1],face[(k+1)%len(face)]

def stars(faces):
    """The checked alternating star has a complete one-circle proper chart."""
    for o in sorted(set().union(*map(set,faces))):
        incident=[i for i,f in enumerate(faces) if o in f]
        if len(incident)!=4:continue
        base=max(incident,key=lambda i:len(faces[i]));e,b=nearby(faces[base],o)
        left,right=(next((i for i in incident if i!=base and v in nearby(faces[i],o)),None) for v in (e,b))
        if left is None or right is None or left==right:continue
        opp,=set(incident)-{base,left,right}; n,m=len(faces[base]),len(faces[left])
        if (m,n) not in ((3,4),(3,5)) or len(faces[opp])!=n or len(faces[right])!=m:continue
        x,=set(nearby(faces[left],o))-{e};y,=set(nearby(faces[right],o))-{b}
        if len({o,e,b,x,y})!=5 or set(nearby(faces[opp],o))!={x,y}:continue
        yield dict(o=o,e=e,b=b,x=x,y=y,faces=[base,left,right,opp],
                   vertices=sorted(set().union(*(faces[i] for i in incident))))

def distances(faces):
    out={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            gap=min(j-i,len(f)-j+i)
            d=arb(1) if gap==1 else (arb.pi()*gap/len(f)).sin()/(arb.pi()/len(f)).sin()
            out[tuple(sorted((f[i],f[j])))]=d*d
    return out

def candidates(faces):
    edges={tuple(sorted(e)) for f in faces for e in combinations(f,2)}
    for left,right in combinations(stars(faces),2):
        a,b=set(left['vertices']),set(right['vertices']);pins=sorted(a&b)
        if len(pins)!=2:continue
        bars=[[u,v] for u in sorted(a-b) for v in sorted(b-a) if tuple(sorted((u,v))) in edges]
        if len(bars)>=2:yield dict(left=left,right=right,pins=pins,bars=bars)

def pose(faces,s,name):
    o,e,b,x,y=[s[k] for k in ('o','e','b','x','y')]
    base,left,right,opp=s['faces'];n=len(faces[base]);m=len(faces[left])
    beta=-(2*arb.pi()/n).cos();sb=(2*arb.pi()/n).sin()
    alpha=-(2*arb.pi()/m).cos();sa=(2*arb.pi()/m).sin()
    bound=(1+alpha*beta-sa*sb).union(1+alpha*beta+sa*sb)
    if not bound>0:raise ValueError('The star has no uniform contact inverse')
    code=[f'static bool {name}(Positions& p,AC rot){{',
          f'p[{o}]={{0,0,0}};p[{e}]={{1,0,0}};p[{b}]={{{expr(beta)},{expr(sb)},0}};',
          f'p[{x}]={{{expr(alpha)},{expr(sa)}*rot.c,{expr(sa)}*rot.s}};',
          f'A den=A(1)+dp(p[{x}],p[{b}]);if(!clip(den,{constant(bound)}))return false;',
          f'p[{y}]=neg(times({expr(alpha+beta)}/den,sum(p[{x}],p[{b}])),p[{e}]);']
    known={o,e,b,x,y}
    for fi,(u,v) in zip(s['faces'],[(e,b),(e,x),(b,y),(x,y)]):
        for z in faces[fi]:
            if z not in known:
                a,c=affine(faces[fi],[o,u,v],z)
                code.append(f'p[{z}]=sum(times({expr(a)},p[{u}]),times({expr(c)},p[{v}]));');known.add(z)
    if known!=set(s['vertices']):raise ArithmeticError('Incomplete one-fold star')
    return '\n'.join(code+['return true;}'])

def generate(faces,spec):
    a,b=spec['left'],spec['right'];p,q=spec['pins'];bars=spec['bars'];d=distances(faces)
    va,vb=a['vertices'],b['vertices'];seed=set(va)|set(vb)
    tail,steps,reached=compiler(faces,seed,12,seed_faces=set(a['faces']+b['faces']))
    text=[f'#include "{ARM.relative_to(ROOT)}"','using namespace arm;',tail,
          f'#include "{HEADER.relative_to(ROOT)}"',pose(faces,a,'left'),pose(faces,b,'right'),
          'static bool finish(Positions& p){']
    for (i,j),r in d.items():
        if i in seed and j in seed:text.append(f'if(nonzero((distance(p[{i}],p[{j}])-{expr(r)}).range))return false;')
    text+=['return initial_geometry(p) && '+('step_0(p)' if steps else 'true')+';}',
           'static bool keep(I t,I u,int c,int d){Positions a{},b{};',
           'if(!left(a,trig_a(independent(t,0),c))||!right(b,trig_a(independent(u,1),d)))return false;',
           f'static const std::array<int,{len(va)}> va={{{",".join(map(str,va))}}};',
           f'static const std::array<int,{len(vb)}> vb={{{",".join(map(str,vb))}}};',
           f'static const std::array<PinChord,{len(bars)}> chords={{{{'+','.join(f'{{{i},{j},{expr(d[tuple(sorted((i,j)))])}}}' for i,j in bars)+'}};',
           f'return join_pins(a,b,{p},{q},va,vb,chords,finish);'+'}',
           'extern "C" void filter(unsigned* rows,int n,int d){for(int i=0;i<n;i++,rows+=5)rows[4]=keep(tc(rows[2],d),tc(rows[3],d),rows[0],rows[1]);}']
    return '\n'.join(text),dict(**spec,reached_vertices=reached,extension=steps)

def build(faces,spec,out):
    out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(192):code,plan=generate(faces,spec)
    data=code.encode()
    digest=hashlib.sha256(data+HEADER.read_bytes()+b''.join(p.read_bytes() for p in sorted(dependencies(ARM)))).hexdigest()
    cpp=out/'equations.cpp';cpp.write_bytes(data);name=out/('pin-'+digest[:16]+('.dylib' if sys.platform=='darwin' else '.so'))
    if not name.exists():
        tmp=out/f'.pin-{os.getpid()}.tmp'
        subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','-fno-fast-math','-ffp-contract=off','-I'+str(ROOT),str(cpp),'-o',str(tmp)],check=True)
        tmp.replace(name)
    fn=ctypes.CDLL(str(name)).filter;fn.argtypes=[ctypes.c_void_p,ctypes.c_int,ctypes.c_int];fn.restype=None
    return fn,digest,plan

def save(path,value):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

def solve(source,out,workers=1,*,depth=18,seconds=60):
    source,out=Path(source),Path(out);out.mkdir(parents=True,exist_ok=True)
    raw=source.read_bytes();source_hash=hashlib.sha256(raw).hexdigest()
    if (out/'result.json').is_file() and json.loads((out/'result.json').read_bytes()).get('input_sha256')!=source_hash:
        raise ValueError('The two-pin output belongs to another input')
    labels,faces=normalized(json.loads(raw));start=monotonic()
    options=sorted(candidates(faces),key=lambda s:-len(s['bars']))
    reports=[];evidence=['result.json'];complete=False;stops=[];max_rows=120000
    for idx,spec in enumerate(options):
        if seconds and idx and monotonic()-start>=seconds:
            stops.append('time_slice');break
        where=out/f'star-{idx}';fn,key,plan=build(faces,spec,where)
        save(where/'plan.json',dict(plan=plan,labels=labels))
        ident=dict(input_sha256=source_hash,kernel=key,stars=spec)
        remaining=0 if not seconds else max(.001,(seconds-(monotonic()-start))/(len(options)-idx))
        state=run(fn,where,ident,depth,workers,remaining,max_rows=max_rows)
        reports.append(dict(chart=idx,candidates=len(options),depth=state['depth'],remaining=state['remaining'],
                            seconds=monotonic()-start))
        evidence+=['star-%d/plan.json'%idx,'star-%d/equations.cpp'%idx,'star-%d/run.json'%idx,'star-%d/%s'%(idx,state['frontier'])]
        if state['complete']:
            complete=True;break
        stops.append('depth_limit' if state['depth']>=depth else
                     'row_limit' if state['remaining']>max_rows else 'time_slice')
    reason='Two pinned stars have no compatible embedded extension.' if complete else ('Pinned-star charts retain unresolved regions.' if options else 'No eligible pair of two-pin star fragments.')
    report=dict(status='empty' if complete else 'open' if options else 'unsupported',route='two pinned one-fold fragments',
                complete=complete,global_search_complete=complete,reason=reason,realizations=[],accepted_count=0 if complete else None,
                input_sha256=source_hash,charts=reports,evidence=evidence,seconds=monotonic()-start,
                continuation=continuation([] if complete else stops if options else ['unsupported']))
    save(out/'result.json',report);return report

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--input',type=Path,required=True);cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--workers',type=int,default=1);cli.add_argument('--depth',type=int,default=18);cli.add_argument('--seconds',type=float,default=60)
    a=cli.parse_args()
    if not 1<=a.depth<=28 or a.workers<1 or a.seconds<0:cli.error('Invalid resource limits')
    if 'SRP_RUN_DIRECTORY' not in os.environ:
        from input_policy import configure
        source,out=a.input.resolve(),a.out.resolve()
        if out==ROOT or out.is_relative_to(ROOT/'software') or out.is_relative_to(ROOT/'examples'):
            cli.error('Choose a separate output directory')
        out.mkdir(parents=True,exist_ok=True);configure(source,out)
    info=solve(a.input,a.out,a.workers,depth=a.depth,seconds=a.seconds)
    print(info['status'],info['reason'],round(info['seconds'],3),'seconds')
    raise SystemExit(0 if info['complete'] else 3)
