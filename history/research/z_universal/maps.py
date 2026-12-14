"""Blindly emit the angular candidate maps of a pass Z vertex/pentagon stratum.

plantri supplies possible facet maps. Every quadrilateral receives each allowed
angle word. Native filters use local curvature, spherical-link hinge ranges,
and shared-length implications. The map key identifies mirror images. Each
record has the canonical ID and face format understood by pp_stratum.geometry.
"""
import argparse
import fcntl
from functools import cache
from hashlib import sha256
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT / 'research'
PLANTRI = SRC / 'vendor' / 'plantri55' / 'plantri.c'
sys.path.append(str(SRC / 'pp40_blind'))
from hinge_sweep import unpack


@cache
def build(cache_dir):
    cache_dir.mkdir(parents=True, exist_ok=True)
    # Reconstruct the complete hinge table from the angle alphabet even when
    # reusing a compiled worker. No previously catalogued body is an input.
    hinges = SRC / 'pp40_blind/six_contacts/polygon_hinges'
    with TemporaryDirectory(dir=cache_dir) as temp:
        header = Path(temp)/'hinges.hpp'
        subprocess.run([sys.executable,hinges.with_suffix('.py'),'--header',header],
                       stdout=subprocess.DEVNULL,check=True)
        if header.read_bytes()!=hinges.with_suffix('.hpp').read_bytes():
            raise RuntimeError('compiled hinge table disagrees with its exact derivation')
    cc = shlex.split(os.environ.get('CC', 'cc'))
    cxx = shlex.split(os.environ.get('CXX', 'c++'))
    cflags = ['-O3', '-DMAXN=64', '-Iresearch', '-DPLUGIN="parquet_az345_native_plugin.c"']
    cppflags = ['-O3', '-std=c++17']
    stamp = sha256()
    for driver, flags, source in [(cc,cflags,PLANTRI), (cxx,cppflags,HERE/'maps.cpp')]:
        stamp.update(json.dumps(driver+flags).encode())
        deps = subprocess.check_output([*driver,*flags,'-MM','-MT','worker',str(source)],
                                       cwd=ROOT,text=True).replace('\\\n',' ')
        for dep in sorted(shlex.split(deps.split(':',1)[1])):
            path = (ROOT / dep).resolve()
            if path.is_relative_to(ROOT):
                stamp.update(str(path.relative_to(ROOT)).encode()+b'\0'+path.read_bytes())
    binary = cache_dir / ('maps-' + stamp.hexdigest())
    with (cache_dir/'.build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not binary.exists():
            with TemporaryDirectory(dir=cache_dir) as temp:
                obj=Path(temp)/'plantri.o'
                exe=Path(temp)/'maps'
                subprocess.run([*cc,*cflags,'-c',str(PLANTRI),'-o',str(obj)],cwd=ROOT,check=True)
                subprocess.run([*cxx,*cppflags,str(HERE/'maps.cpp'),str(obj),'-lsqlite3','-o',str(exe)],
                               cwd=ROOT,check=True)
                exe.replace(binary)
    return binary


def generate(vertices, pentagons, output, *, counts=None, cache=None, strategy="early", hosting="auto"):
    """Write exactly this cell's candidates to output. Unspecified counts are free."""
    started=monotonic()
    if not 4<=vertices<=60 or pentagons<0:
        raise ValueError('expected 4..60 vertices and a nonnegative pentagon count')
    if hosting not in ('auto','primal','dual'):raise ValueError('invalid hosting strategy')
    if strategy not in ("early","baseline"):raise ValueError("invalid coloring strategy")
    counts=dict(counts or {})
    if any(k not in ('T','Q','R','A','Z') or not isinstance(v,int) or v<0 for k,v in counts.items()):
        raise ValueError('face counts must be nonnegative integers keyed by T,Q,R,A,Z')
    output=Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    stats=dict(vertices=vertices,pentagons=pentagons,counts=counts,hosts=0,selected=0,
               strategy=strategy,marking_nodes=0,early_fold_rejections=0,terminal_markings=0,common_hinges=0,length_filter=0,candidates=0)
    # Euler and the positive-curvature charge bound first decide empty cells.
    weight=2*vertices-4-3*pentagons
    q=counts.get('Q')
    if q is None and all(k in counts for k in 'RAZ'):
        q=sum(counts[k] for k in 'RAZ')
    t=counts.get('T')
    if q is None and t is not None and (weight-t)%2==0:
        q=(weight-t)//2
    impossible=(pentagons>12 or vertices>24+3*pentagons or weight<4
                or counts.get('Z',2)<2
                or (t is not None and (t>weight or (weight-t)%2))
                or (q is not None and (q<2 or 2*q>weight or (t is not None and t+2*q!=weight)
                                        or sum(counts.get(k,0) for k in 'RAZ')>q)))
    temp=None
    try:
        with NamedTemporaryFile(dir=output.parent,mode='w',delete=False) as out:
            temp=Path(out.name)
            if not impossible:
                exe=build(Path(cache).resolve() if cache else ROOT/'tmp/z-universal/bin')
                if hosting=='dual' and q is None:
                    raise ValueError('dual hosting requires a fixed number of triangles or quadrilaterals')
                faces = pentagons + weight - q if q is not None else None
                dual = hosting=='dual' or (hosting=='auto' and faces is not None and faces<vertices)
                if dual and faces>60:raise ValueError('dual host exceeds the 60-vertex worker')
                order = faces if dual else vertices
                min_degree=4 if dual and weight==2*q else 3
                opt=f'-pc3m{min_degree}f5u'
                stats['hosting']='dual' if dual else 'primal'
                stats['host_order']=order
                if q is not None:
                    # F = p + Q + T and E = V + F - 2.
                    opt+='e'+str(vertices+pentagons+weight-q-2)
                env={k:v for k,v in os.environ.items() if not k.startswith('PASS_Z_')}
                env.update({'PASS_Z_'+k:str(v) for k,v in counts.items()})
                env['PASS_Z_P']=str(pentagons)
                env['PASS_Z_V']=str(vertices)
                if dual:env['PASS_Z_DUAL']='1'
                if strategy=='baseline':env['PASS_Z_BASELINE']='1'
                with NamedTemporaryFile(mode='w+') as diagnostics:
                    with subprocess.Popen([str(exe),opt,str(order)],env=env,stdout=subprocess.PIPE,
                                          stderr=diagnostics,text=True) as proc:
                        emitted=0
                        for line in proc.stdout:
                            key,body=line.split()
                            record=dict(id=sha256(bytes.fromhex(key)).hexdigest(),faces=unpack(bytes.fromhex(body)))
                            out.write(json.dumps(record,separators=(',',':'))+'\n')
                            emitted+=1
                        result=proc.wait()
                    diagnostics.seek(0)
                    log=diagnostics.read()
                if result:raise RuntimeError(log)
                summaries=[l for l in log.splitlines() if l.startswith('PASS_Z_COUNTS ')]
                if len(summaries)!=1:raise RuntimeError('Missing native exhaustion counters: '+log)
                stats.update(json.loads(summaries[0].split(' ',1)[1]))
                if emitted!=stats['candidates']:raise RuntimeError('candidate count mismatch')
            else:
                stats['empty_by_budget']=True
        temp.replace(output)
    finally:
        if temp is not None:temp.unlink(missing_ok=True)
    stats.update(topology_exhausted=True,seconds=round(monotonic()-started,4))
    return stats


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('vertices',type=int);p.add_argument('pentagons',type=int)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--hosting',choices=['auto','primal','dual'],default='auto')
    p.add_argument('--strategy',choices=['early','baseline'],default='early')
    for k,title in zip('TQRAZ',['triangles','quadrilaterals','rectangles','parallelograms','trapezoids']):
        p.add_argument('--'+title,dest=k,type=int)
    a=p.parse_args()
    print(json.dumps(generate(a.vertices,a.pentagons,a.output,
                              counts={k:getattr(a,k) for k in 'TQRAZ' if getattr(a,k) is not None},strategy=a.strategy,hosting=a.hosting),
                     indent=2))
