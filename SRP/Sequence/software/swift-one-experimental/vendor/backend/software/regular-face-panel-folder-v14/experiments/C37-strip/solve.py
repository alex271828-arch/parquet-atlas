"""Search a recognized two-contact pentagon strip using only an input face list."""
import argparse
from collections import Counter
import fcntl
from hashlib import sha256
from importlib.util import spec_from_file_location, module_from_spec
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from time import monotonic

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
V14 = HERE.parents[1]
OUTPUTS = V14.parent
KERNELS = OUTPUTS / 'regular-face-staged-runner-adaptive-v7/native'
V12 = OUTPUTS / 'regular-face-fold-intersections-v12'
SOURCE_CPP = V12 / 'experiments/pentagon-assembly/release-proper/strip_cover.cpp'
sys.path.insert(0, str(V14))
from folder import CENSUS, load_faces, write, content_hash, file_hash
from read_policy import ProjectInputs
from compat import transfer
from flint import ctx
sys.path.insert(0, str(HERE.parent / 'C37-metric'))
from link_ranges import generate as link_ranges
FRAGMENT = HERE.parent / 'C37-fragment'
sys.path.insert(0, str(FRAGMENT))
from orbit import rotation
from smooth_native import height_chart, smooth_search_text

HEIGHT_PARTS = (HERE/'height_geometry.cpp.in', HERE/'height_main.cpp.in')
FRAME_PARTS = (FRAGMENT/'frame_tail.cpp', FRAGMENT/'smooth_motion.cpp')
PRE_DISPATCH_SOURCES = {
    'regular-face-panel-folder-v14/experiments/C37-strip/solve.py': '4de34f6f1bba57cdebac879e1aab48af74e0083cca38eabef6de9584f327176d',
    'regular-face-panel-folder-v14/folder.py': 'a8df53163d48eafea308f6b168b2708bf4b67fa2fc474bbdf71c33bce066c1d6',
    'regular-face-panel-folder-v14/read_policy.py': 'cc0a215246c5d928e5589d8ea6fd6e4c19eb309d69886bf8f77dec67c6bb6f54',
}
PRE_ORDER_SOURCES = {
    'regular-face-panel-folder-v14/experiments/C37-strip/solve.py': 'ddc41b3760bf9e0ea21576e95f3493060bad22c6b449183620e9166725d0e888',
    'regular-face-panel-folder-v14/folder.py': '285317a79f0d953917783e7fac5576e3cf13162fa501df84e51d1ff53ff17eaf',
}


class StripInputs(ProjectInputs):
    def audit(self,event,args):
        # These two .in files are native program sources with a template suffix.
        if event=='open' and self.active and args and isinstance(args[0], (str,bytes)):
            p=Path(os.fsdecode(args[0])).resolve()
            if p in HEIGHT_PARTS:
                self.sources.add(str(p))
                return
        super().audit(event,args)

import networkx as nx

# Native vertex slots are a fixed chart convention. The seed contains cyclic
# incidences only. No target vertex numbers or geometric solutions appear here.
STENCIL = [
    (2,4,8),(5,2,8,9,10),(8,4,14,15,16),(9,8,16),(10,9,17),
    (5,10,18),(15,14,22),(16,15,23),(9,16,24),(17,9,24),(10,17,25),
    (18,10,25),(19,18,25),(15,22,28),(23,15,28),(16,23,24),(17,24,29),
    (25,17,29,30,31),(19,25,31),(23,28,34),(24,23,34,35,29),(30,29,35),
]
FOLD_SLOTS = (9,15,8,24)
FLAGS = ['-O3','-std=c++17','-ffp-contract=off','-fno-fast-math']


def load_plan():
    # v12 also provides a module named "plan". Load the local native compiler
    # under a unique name so its import of the v12 topology provider is unambiguous.
    spec = spec_from_file_location('strip_native_plan', HERE / 'plan.py')
    compiler = module_from_spec(spec)
    spec.loader.exec_module(compiler)
    from sample import configure, matches
    template = dict(enumerate(STENCIL))
    def chart(faces):
        _, proposals = configure(faces)
        for match in matches(template, faces):
            vm = match['vertices']
            for proposal in proposals:
                if tuple(proposal[k] for k in ('A','B','i','j','k')) == tuple(vm[i] for i in (8,29,17,24,23)):
                    return proposal, vm
        raise ValueError('No oriented seven-bar strip matching the native stencil')
    compiler.chart = chart
    return compiler


def face_maps(faces):
    def boundary(face):
        return frozenset(frozenset((a,b)) for a,b in zip(face, face[1:]+face[:1]))
    surface = set(map(boundary, faces))
    graph = nx.Graph()
    graph.add_edges_from(tuple(edge) for face in surface for edge in face)
    for g in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        if {boundary([g[v] for v in f]) for f in faces} == surface:
            yield g


def order_files(model, symmetries, height):
    # The first two post-closure sphere lifts are a distance whose image
    # may already be fixed by the seed strip. The native roles transfer to
    # the input's actual vertices through the compiler's incidence match.
    tail = height.split('bool admissible(S u,S t,',1)[1]
    lifts = list(map(int,re.findall(r'P\[(\d+)\]=twin\(',tail)))
    if len(lifts)!=4:
        raise ValueError('Unexpected post-closure lift schedule in signed-height source')
    a,b=lifts[:2]
    known=set(model['core']).difference(lifts)
    first={a,b}
    proposals=[]
    for g in symmetries:
        other={g[a],g[b]}
        if other!=first and other<=known and {g[v] for v in other}==first:
            proposals.append((tuple(sorted(other)),tuple(sorted(g.items()))))
    if not proposals:return {}
    (c,d),permutation=min(proposals)
    hook=f'know({b});'
    # Change only the signed branches of the separate order program.
    offset=height.index('bool admissible(S u,S t,')
    code=height[:offset]+replace_once(height[offset:],hook,hook+f'''
    S order_gap=dist(P[{a}],P[{b}])-dist(P[{c}],P[{d}]);
    if(finite(order_gap) && order_gap.u<0)continue;''')
    input_vertex={native:int(v) for v,native in model['labels'].items()}
    witness=dict(native_pairs=[[a,b],[c,d]],input_index_pairs=[[input_vertex[a],input_vertex[b]],
                [input_vertex[c],input_vertex[d]]],input_index_permutation=[[input_vertex[x],input_vertex[y]]
                for x,y in permutation],representative='squared distance of first pair >= squared distance of second')
    return {'order.cpp':code,'order-witness.json':json.dumps(witness,indent=2)+'\n'}


def link_header(ranges):
    rows = ',\n'.join('{%d,%d,%s,%s}' % (a,b,lo.hex(),hi.hex())
                       for (a,b),(lo,hi) in sorted(ranges.items()))
    return """bool violates_link_ranges(int vertex) {
 struct Row { int a,b; double lo,hi; };
 static constexpr std::array<Row,%d> rows{{ %s }};
 for (const auto& r: rows) {
  if ((vertex!=-1 && vertex!=r.a && vertex!=r.b) || !has(r.a) || !has(r.b)) continue;
  I d = sq(I(P[r.a][0])-I(P[r.b][0])) + sq(I(P[r.a][1])-I(P[r.b][1]))
       +sq(I(P[r.a][2])-I(P[r.b][2]));
  if(finite(d) && (d.l>r.hi || d.u<r.lo)) return true;
 }
 return false;
}
""" % (len(ranges),rows)


def replace_once(text, original, updated):
    if text.count(original)!=1:
        raise ValueError('The native source no longer matches its signed-height interface')
    return text.replace(original,updated)


def height_sources(faces, model, cpp):
    prefix = cpp.split('int main(int argc,')[0]
    local = replace_once(prefix, 'void geometry(S u,S t,bool iu,bool it,int word){',
                         'I source_cos,source_sin; int mode=1;\nvoid geometry(S u,S t,bool iu,bool it,int word){')
    local = replace_once(local,'P[24]={cs60,ss60*ct,ss60*st};','')
    local = replace_once(local,'5,2,14,4,24})know(k);','5,2,14,4})know(k);')
    local = replace_once(local,' P[17]=twin(P[9],P[10],P[24],(word&1)?1:-1);',HEIGHT_PARTS[0].read_text())
    result = {'height.cpp':local+HEIGHT_PARTS[1].read_text()}
    try:
        walk,cosine,_,vertices = rotation(faces,model,True)
    except ValueError:
        return result
    if len(walk)!=5:
        return result
    model['five_cycle'] = {'contacts':walk,'outgoing':cosine,'frame_vertices':vertices}
    prefix = replace_once(prefix,'void geometry(S u','I outgoing_cos;\nvoid geometry(S u')
    mark = 'S si=clamp(-C(2)*K*sj/den,-1,1);'
    prefix = replace_once(prefix,mark,mark+'\n if(finite('+cosine+'))outgoing_cos=I('+cosine+');')
    defines = '\n'.join(f'#define {name} {v}' for name,v in zip(('V0','V1','V2','VS'),vertices))
    result['frame.cpp'] = ('#include <iomanip>\n#include <map>\n'+defines+'\n'
                           +height_chart(prefix)+smooth_search_text(FRAME_PARTS[0].read_text()))
    return result


def compile_inputs(faces, compiler):
    if any(len(f) not in (3,5) for f in faces):
        raise ValueError('This chart compiler supports triangles and pentagons')
    if len({v for f in faces for v in f}) > 64:
        raise ValueError('This native chart supports at most 64 vertices')
    model = compiler.compile(faces)
    symmetries=list(face_maps(model['faces']))
    maps=sorted({tuple(g[v] for v in FOLD_SLOTS) for g in symmetries})
    if FOLD_SLOTS not in maps:raise ValueError('Fold slots did not map to themselves')
    with ctx.workprec(192):
        ranges = link_ranges(model['faces'])
    model['link_distance_bounds'] = len(ranges)
    core = sorted({v for f in STENCIL for v in f})
    if core != model['core']:
        raise ValueError('Matched native slots differ from the stencil')
    native = SOURCE_CPP.read_text().split('bool blocked(',1)
    if len(native)!=2 or native[0].count('V P[40]')!=1 or native[0].count('#include "hinge_rules.hpp"')!=1:
        raise ValueError('The native chart source no longer has its supported interface')
    tail = (HERE/'tail.cpp').read_text()
    hook = 'bool conflict(const vector<Tet>& ws, int vertex=-1){'
    if tail.count(hook)!=1:
        raise ValueError('Native interval test interface changed')
    tail = tail.replace(hook,'#include "link_ranges.hpp"\n'+hook+'\n if(violates_link_ranges(vertex))return true;')
    cpp = native[0].replace('V P[40]', 'V P[64]').replace('#include "hinge_rules.hpp"',
                       '#include "target.hpp"\n#include "transfer.hpp"') + tail
    rows = ',\n'.join('{'+','.join(map(str,r))+'}' for r in maps)
    optional = height_sources(faces,model,cpp)
    optional.update(order_files(model,symmetries,optional['height.cpp']))
    text = {'target.hpp':compiler.header(model),'link_ranges.hpp':link_header(ranges),'strip_maps.hpp':'static const int mapped_folds[][4]={'+rows+'};\n',
            'transfer.hpp':(HERE/'transfer.hpp').read_text(),'cover.cpp':cpp,'witnesses.tsv':'',
            'model.json':json.dumps(model,indent=2)+'\n','stencil.json':json.dumps(STENCIL)+'\n'}
    text.update(optional)
    text.update({name:(KERNELS/name).read_text() for name in ('interval_kernel.hpp','jet_kernel.hpp')})
    return text, len(model['steps']), len(maps), len(ranges)


def source_hashes():
    paths = {Path(__file__).resolve(), SOURCE_CPP, HERE/'tail.cpp', HERE/'transfer.hpp',
             HERE/'sample.py', HERE/'plan.py', HERE/'compat.py', KERNELS/'interval_kernel.hpp',KERNELS/'jet_kernel.hpp',
             V12/'experiments/pentagon-assembly/release/recognize.py'}
    paths.update((*HEIGHT_PARTS,*FRAME_PARTS))
    for module in list(sys.modules.values()):
        name = getattr(module, '__file__', None)
        if name and (p:=Path(name).resolve()).is_relative_to(OUTPUTS) and p.suffix=='.py':
            paths.add(p)
    return {str(p.relative_to(OUTPUTS)):file_hash(p) for p in sorted(paths)}


def frontier_info(path):
    levels = Counter()
    with path.open() as f:
        for row in f:
            iu,it,word,lev,x,y = map(int,row.split())
            if iu not in (0,1) or it not in (0,1) or not 0<=word<8 or not 0<=lev<=44 or not (0<=x<2**lev and 0<=y<2**lev):
                raise ValueError('Malformed native frontier')
            levels[lev] += 1
    return levels


def executable(out,name,cxx):
    exe=out/name
    record=out/(name+'-binary.json')
    if record.exists():
        if not exe.is_file() or file_hash(exe)!=json.loads(record.read_text())['sha256']:
            raise ValueError('A native executable changed: '+name)
    else:
        tmp=out/(name+'.build')
        subprocess.run([cxx,*FLAGS,str(out/(name+'.cpp')),'-o',str(tmp)],check=True)
        tmp.replace(exe)
        write(record,dict(sha256=file_hash(exe)))
    return exe


def filter_complete_frontier(out,root,levels,programs,prefix,steps,time_limit):
    path=root
    logs=[]
    evidence=[]
    for name in ('height','order','frame'):
        left=time_limit-monotonic() if time_limit is not None else None
        if name not in programs or not levels or (left is not None and left<1) or min(levels)<8:
            continue
        dest=out/(prefix+'-'+name+'.tsv')
        scratch=dest.with_suffix('.partial')
        journal=dest.with_suffix('.json')
        if name in ('height','order'):
            args=[programs[name],path,scratch,out/'witnesses.tsv',('8' if name=='order' else '4'),str(min(6,steps))]
        else:
            grid=min(min(levels),11)
            groups=set()
            # Avoid quadratic storage for diffuse frontiers. A coarser group
            # always remains a conservative superset of its fine groups.
            cells=[tuple(map(int,row.split())) for row in path.read_text().splitlines()]
            while grid:
                groups={(a,b,w,x>>(d-grid),y>>(d-grid)) for a,b,w,d,x,y in cells}
                if len(groups)<=384:break
                grid-=1
            args=[programs[name],path,scratch,journal.with_suffix('.partial.json'),str(grid),'5','1500000']
        tic=monotonic()
        try:
            proc=subprocess.run(list(map(str,args)),check=True,timeout=left,capture_output=True,text=True,
                                env={k:v for k,v in os.environ.items() if k!='FRAME_DIAGNOSTICS'})
        except subprocess.TimeoutExpired:
            logs.append(dict(method=name,completed=False,reason='time allowance reached',seconds=monotonic()-tic))
            break
        data=json.loads(Path(args[3]).read_text() if name=='frame' else proc.stdout)
        n=sum(levels.values())
        total=data['local']+data['frame_excluded']+data['retained'] if name=='frame' else data['cells']
        if total!=n or (name!='frame' and data['excluded']+data['retained']!=n):
            raise ValueError('Inconsistent signed-height filter accounting')
        updated=frontier_info(scratch)
        if sum(updated.values())!=data['retained']:
            raise ValueError('Signed-height output length differs from its completion journal')
        scratch.replace(dest)
        evidence.append(dest)
        if name=='order':
            # Every admissible body has a relabeling satisfying the comparison.
            # A nonempty representative subset cannot replace the full domain
            # used in the next stage's fold transfer. Keep all prior cells.
            data.update(representative_cells=data['retained'],representative_file=dest.name,
                        representative_sha256=file_hash(dest),source_sha256=file_hash(out/'order.cpp'),
                        witness=json.loads((out/'order-witness.json').read_text()))
            if data['retained']:
                data.update(retained=n,excluded=0)
                dest=path;updated=levels
        data.update(method=name,completed=True,input=path.name,input_sha256=file_hash(path),
                    output=dest.name,output_sha256=file_hash(dest),seconds=monotonic()-tic,
                    arguments=list(map(str,args[4:])))
        write(journal,data)
        evidence.append(journal);logs.append(data);path=dest;levels=updated
    return path,levels,logs,evidence


def solve(faces, out, args):
    py = load_plan()
    from plan import normalized
    face_cycles, original_labels = normalized(faces)
    unsupported = None
    try:
        files, steps, maps, bounds = compile_inputs(face_cycles, py)
    except (ValueError, KeyError, AssertionError, StopIteration) as exc:
        unsupported = str(exc) or type(exc).__name__
        files, steps, maps, bounds = {}, 0, 0, 0
    cxx = shutil.which(os.environ.get('CXX','c++'))
    if not unsupported and not cxx:
        raise ValueError('C++ compiler not found')
    version = subprocess.check_output([cxx,'--version'],text=True).splitlines()[0] if not unsupported else None
    files['input.json'] = json.dumps({'faces':faces},indent=2)+'\n'
    files['labels.json'] = json.dumps(original_labels)+'\n'
    manifest = dict(schema='seven-bar-strip-v1',faces_sha256=content_hash(faces),
                    sources=source_hashes(), compiler=version,flags=FLAGS,unsupported=unsupported,
                    file_sha256={n:sha256(s.encode()).hexdigest() for n,s in files.items()})
    manifest_path = out/'manifest.json'
    legacy = False
    upgrade = False
    if manifest_path.exists():
        saved = json.loads(manifest_path.read_text())
        if saved!=manifest:
            original_files={n:h for n,h in manifest['file_sha256'].items() if n not in ('order.cpp','order-witness.json')}
            original_sources=dict(manifest['sources'])
            original_sources.pop('regular-face-fold-intersections-v12/experiments/pentagon-assembly/release/recognize.py')
            original=dict(manifest,file_sha256=original_files)
            if saved==dict(original,sources={**original_sources,**PRE_ORDER_SOURCES}):
                # Only an optional absence test was added. No original kernel,
                # face, solver input, compiler flag or earlier frontier changes.
                upgrade=True
            elif saved==dict(original,sources={**original_sources,**PRE_DISPATCH_SOURCES}):
                legacy=True  # This older profile remains completed-cache-only.
            else:
                raise ValueError('Face list, source, chart, or compiler differs. Use a fresh run directory.')
        if any(not (out/n).is_file() or file_hash(out/n)!=h for n,h in saved['file_sha256'].items()):
            raise ValueError('A bound run input changed')
    else:
        if any(p.name!='.writer.lock' for p in out.iterdir()):
            raise ValueError('Use a new or previously initialized strip run directory')
        for n,s in files.items():(out/n).write_text(s)
        write(manifest_path,manifest)
    result_file = out/'result.json'
    def report(status, reason, checkpoint=None):
        if status=='absent' and any(f.get('method')=='order' and f.get('representative_cells')==0
                                     for f in (checkpoint or {}).get('filters',[])):
            reason='Swapped strip distances exclude every admissible whole-body realization'
        record = dict(status=status,reason=reason,global_search_complete=status=='absent',
                      provisional=True,independent_certificate_replay=False,accepted_count=0 if status=='absent' else None,
                      faces_sha256=manifest['faces_sha256'],mapped_strips=maps,extension_steps=steps,link_distance_bounds=bounds,
                      signed_height=args.signed_height,strip_supported=unsupported is None,
                      five_cycle_available='frame.cpp' in files,order_available='order.cpp' in files,checkpoint=checkpoint)
        if status=='absent' and result_file.is_file():
            stored=json.loads(result_file.read_text())
            if stored.get('status')=='absent':
                if (stored.get('faces_sha256')!=manifest['faces_sha256'] or stored.get('checkpoint')!=checkpoint
                        or stored.get('accepted_count')!=0 or stored.get('global_search_complete') is not True):
                    raise ValueError('Completed strip result differs from its bound checkpoint')
                # Historical parent results bind the exact bytes of this file.
                return dict(stored,strip_supported=record['strip_supported'],order_available=record['order_available'])
        write(result_file,record)
        return record
    cursor = out/'checkpoint.json'
    cp = json.loads(cursor.read_text()) if cursor.exists() else None
    if legacy and (not cp or cp['pending']!=0):
        raise ValueError('Cannot resume an open search from an earlier strip implementation. Use a fresh run directory.')
    if cp:
        if json.loads((out/f"stage-{cp['stage']:04d}-commit.json").read_text()) != cp:
            raise ValueError('Checkpoint differs from its committed stage')
        for name,h in cp['evidence_sha256'].items():
            if file_hash(out/name)!=h:raise ValueError('Checkpoint evidence changed: '+name)
        if cp['frontier'] not in cp['evidence_sha256'] or sum(frontier_info(out/cp['frontier']).values())!=cp['pending']:
            raise ValueError('Checkpoint count differs from its bound frontier')
        if cp['pending']==0:return report('absent','Complete strip frontier is empty',cp)
    if upgrade:
        # The parent checkpoint remains the authoritative, unrestricted seed.
        # Publish the augmented manifest only after the committed evidence was checked.
        write(out/'manifest-before-order.json',saved)
        for name in manifest['file_sha256'].keys()-saved['file_sha256'].keys():
            (out/name).write_text(files[name])
        write(manifest_path,manifest)
    if unsupported:return report('open','Unsupported strip chart: '+unsupported)
    if args.plan_only:return report('planned','Discovered a seven-bar strip in the face list',cp)
    exe=executable(out,'cover',cxx)
    programs={n:executable(out,n,cxx) for n in ('height','order','frame')
              if n+'.cpp' in files and (args.signed_height=='auto' or args.signed_height==n)}
    deadline = monotonic()+args.seconds if args.seconds else None
    # An existing whole-domain checkpoint can immediately use a newly available
    # order test. A failed trial leaves both that checkpoint and its seed intact.
    if cp and 'order' in programs and not any(f['method']=='order' and f['completed'] for f in cp['filters']):
        initial=cp['pending'];source=out/cp['frontier']
        dest,levels,logs,extra=filter_complete_frontier(out,source,frontier_info(source),{'order':programs['order']},
                                    f"resume-{cp['stage']:04d}",steps,deadline)
        if not levels:
            stage=cp['stage']+1;prefix=f'stage-{stage:04d}'
            counts=out/(prefix+'.json')
            write(counts,dict(initial=initial,visited=0,split=0,excluded=0,pending=initial,seconds=0))
            cp=dict(stage=stage,depth=cp['depth'],limit=cp['limit'],raw_frontier=source.name,raw_pending=initial,
                    frontier=dest.name,pending=0,levels={},filters=logs,native_seconds=0,transfer=None,
                    preceding_frontier_sha256=file_hash(source),
                    evidence_sha256={p.name:file_hash(p) for p in [source,counts,*extra]})
            write(out/(prefix+'-commit.json'),cp);write(cursor,cp)
            return report('absent','Complete strip frontier is empty',cp)
    while deadline is None or monotonic()<deadline:
        stage = cp['stage']+1 if cp else 1
        prefix = f'stage-{stage:04d}'
        depth = min(44,(cp['depth']+4 if cp else 12))
        limit = min(steps, (max(4,cp['limit']+4) if cp else 4))
        seed = out/cp['frontier'] if cp else 'root'
        gridfile = out/(prefix+'.bin')
        grid = transfer(seed,gridfile) if cp else None
        if grid and grid['cells']!=cp['pending']:
            raise ValueError('Transfer input does not match the committed frontier')
        allowance = deadline-monotonic() if deadline is not None else args.chunk_seconds
        if deadline is not None and programs and allowance>10:
            allowance *= .7
        remaining = max(.001,min(args.chunk_seconds,allowance))
        frontier = out/(prefix+'.tsv')
        counts = out/(prefix+'.json')
        command = [str(exe),str(depth),str(limit),str(remaining),str(out/'witnesses.tsv'),str(seed),str(frontier),str(counts)]
        if grid:command.append(str(gridfile))
        subprocess.run(command,check=True)
        nums = json.loads(counts.read_text())
        levels = frontier_info(frontier)
        initial = cp['pending'] if cp else 32
        if nums['initial']!=initial or nums['initial']+3*nums['split']!=nums['excluded']+nums['pending'] or sum(levels.values())!=nums['pending']:
            raise ValueError('Native cover accounting failed')
        evidence = [frontier,counts]+([gridfile] if grid else [])
        filtered, levels, logs, filter_evidence=filter_complete_frontier(out,frontier,levels,programs,prefix,steps,deadline)
        evidence.extend(filter_evidence)
        prev = cp
        cp = dict(stage=stage,depth=depth,limit=limit,raw_frontier=frontier.name,raw_pending=nums['pending'],
                  frontier=filtered.name,pending=sum(levels.values()),filters=logs,
                  levels=dict(levels),native_seconds=nums['seconds'],command=command,transfer=grid,
                  preceding_frontier_sha256=(prev['evidence_sha256'][prev['frontier']] if prev else None),
                  evidence_sha256={p.name:file_hash(p) for p in evidence})
        write(out/(prefix+'-commit.json'),cp)
        write(cursor,cp)
        if not cp['pending']:return report('absent','Complete strip frontier is empty',cp)
        report('open','Some necessary fold cells survive',cp)
        if depth==44 and limit==steps and prev and prev['depth']==depth and prev['limit']==limit:
            unchanged = cp['evidence_sha256'][cp['frontier']] == prev['evidence_sha256'][prev['frontier']]
            # Time-sliced queues can rotate an identical set of depth-limited
            # cells, changing its byte hash even when no box is removed.
            at_limit = (len(levels)==1 and 44 in levels and cp['pending']==prev['pending']
                        and not nums['excluded'] and not nums['split'])
            if unchanged or at_limit:
                return report('open','Native resolution limit reached with surviving cells',cp)
    return report('open','Time allowance reached with surviving cells',cp)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument('--input', type=Path)
    src.add_argument('--case', type=str.upper)
    ap.add_argument('--out',required=True,type=Path)
    ap.add_argument('--seconds',type=float,default=300,help='Native search allowance in seconds, zero for unlimited')
    ap.add_argument('--plan-only',action='store_true',help='Discover the strip and mapped folds without starting the search')
    ap.add_argument('--signed-height',choices=('auto','height','frame','off'),default='auto',
                    help='Use local height exclusion and, if a suitable five-cycle exists, rigid-motion closure')
    ap.add_argument('--chunk-seconds',type=float,default=60,help='Maximum native time per committed chunk')
    args = ap.parse_args()
    if not math.isfinite(args.seconds) or args.seconds<0 or not math.isfinite(args.chunk_seconds) or args.chunk_seconds<=0:
        ap.error('--seconds must be finite and nonnegative; --chunk-seconds must be positive and finite')
    if args.case and not re.fullmatch(r'C[1-9][0-9]*',args.case):
        ap.error('Expected a census ID, for example C37')
    try:
        out = args.out.resolve()
        out.mkdir(parents=True,exist_ok=True)
        source = CENSUS if args.case else args.input.resolve()
        with (out/'.writer.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            guard = StripInputs(OUTPUTS.parent,source,out)
            with guard:
                faces = load_faces(source,args.case)
                result = solve(faces,out,args)
            audit_name = 'last-invocation-inputs.json' if (out/'invocation-inputs.json').exists() else 'invocation-inputs.json'
            write(out/audit_name,guard.record())
    except (ValueError,OSError, subprocess.CalledProcessError) as exc:
        ap.exit(2,f'{ap.prog}: {exc}\n')
    print(json.dumps(result,indent=2))
    return 0 if result['global_search_complete'] or result['status']=='planned' else 3


if __name__=='__main__':
    raise SystemExit(main())
