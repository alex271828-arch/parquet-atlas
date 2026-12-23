"""Certified seven-bar search on one orbit-maximal representative domain.

The geometric strip chart is inherited from v14. V15's native search receives the
same primary rule as every other backend. A second maximum over the pair's
stabilizer can improve the conditioning of the chart's first trilateration. No frontier is transferred to a
different labeling: such a transfer could lose a representative.
"""
import fcntl
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
STRIP14 = HERE.parent / 'regular-face-panel-folder-v14/experiments/C37-strip'


def worker(mode, faces, rule=None, out=None, seconds=0):
    # Older geometry modules and v15 use the same module name "folder". The
    # separate interpreter also keeps their module search paths independent.
    request=dict(faces=faces, rule=rule, out=str(out) if out else None, seconds=seconds)
    child=subprocess.run([sys.executable, '-B', str(Path(__file__).resolve()), mode],
                         input=json.dumps(request), text=True, stdout=subprocess.PIPE, check=True)
    return json.loads(child.stdout)


def plan_strip(faces):
    return worker('plan',faces)


def first_lift_pair(strip):
    """The movable centers of the strip's first three-sphere construction."""
    free=set(strip['ic'])-set(strip['hinge'])
    if len(free)!=1:return None
    q,=free
    return tuple(sorted((q,strip['j'])))


def choose_pair(plan, action):
    """Favor a whole orbit that the chart can evaluate early. Ranks only affect speed."""
    rank=dict(plan['ranks']);fixed=set(map(tuple,plan['prescribed_pairs']))
    candidates=[]
    for e in combinations(action.labels,2):
        if e in fixed or not all(i in rank for i in e):
            continue
        orbit=action.pair_orbit(e)
        if len(orbit)<2 or any(i not in rank for pair in orbit for i in pair):
            continue
        times=[max(rank[i],rank[j]) for i,j in orbit]
        candidates.append(((max(times),min(times)-max(rank[i] for i in e),e),e,orbit))
    if not candidates:return None
    score,preferred,_=min(candidates)
    pivot=first_lift_pair(plan['strip'])
    if pivot is not None and pivot!=preferred and len(action.pair_orbit(pivot,fixing=preferred))==1:
        # Where the old primary has no residual pivot cut, prefer the first
        # lift's denominator if its whole orbit is equally early to evaluate.
        if any(e==pivot and timing[:2]==score[:2] for timing,e,_ in candidates):
            return pivot
    return preferred


def solve_strip(faces, out, rule, *, seconds=0):
    """Return absence only when the complete representative frontier is empty."""
    return worker('search',faces,rule,Path(out).resolve(),seconds)


def info(faces, model):
    contacts={model['strip']['A'],model['strip']['B']}
    seed={v for f in faces if len(f)==5 and contacts.intersection(f) for v in f}
    fixed={tuple(sorted((i,j))) for f in faces for i,j in combinations(f,2)}
    rank={v:0 for v in seed};vertices={v for f in faces for v in f}
    for depth in range(1,len(vertices)+1):
        wave=[v for v in vertices-rank.keys()
              if sum(tuple(sorted((v,i))) in fixed for i in rank)>=3]
        if not wave:break
        rank.update(dict.fromkeys(wave,depth))
    return dict(strip=model['strip'],reached=model['reached'],ranks=sorted(rank.items()),
                extension_steps=len(model['steps']),prescribed_pairs=sorted(fixed))


def orbit_check(model,rule):
    """Emit outward comparisons in native slots. Missing positions impose no test."""
    if rule is None:return ''
    slots={int(v):s for v,s in model['labels'].items()}
    a,b=[slots[v] for v in rule['pair']]
    others=[tuple(slots[v] for v in pair) for pair in rule['orbit'] if pair!=rule['pair']]
    if not others:return ''
    rows=','.join('{%d,%d}'%p for p in others)
    return f"""
 if (has({a}) && has({b})) {{
  S representative = dist(P[{a}],P[{b}]);
  static constexpr int others[][2]={{{rows}}};
  for(const auto& p:others) if(has(p[0]) && has(p[1])) {{
   S gap=representative-dist(P[p[0]],P[p[1]]);
   if(finite(gap) && gap.u<0) return true;
  }}
 }}
"""


def pivot_rule(faces,model,rule):
    """Order the movable centers of the first trilateration under the residual group."""
    from relabeling import FaceAction
    if rule is None:return None
    pair=first_lift_pair(model['strip'])
    if pair is None:return None
    orbit=FaceAction(faces).pair_orbit(pair,fixing=rule['pair'])
    if len(orbit)<2:return None
    return dict(pair=list(pair),orbit=[list(image) for image in orbit],fixing=rule['pair'])


def sources(engine,compiler,faces,model,rule,*,cycle=None):
    if cycle and rule:raise ValueError('Frame closure requires all labelings')
    secondary=pivot_rule(faces,model,rule)
    native=engine.SOURCE_CPP.read_text().split('bool blocked(',1)[0]
    native=engine.replace_once(native,'V P[40]','V P[64]')
    includes='#include "target.hpp"'+ ('\n#include "transfer.hpp"' if cycle else '')
    native=engine.replace_once(native,'#include "hinge_rules.hpp"',includes)
    tail=(engine.HERE/'tail.cpp').read_text()
    tag='bool conflict(const vector<Tet>& ws, int vertex=-1){'
    if cycle is None:
        start=tail.index(' if(use_transfer){',tail.index(tag))
        end=tail.index(' for(const auto&t:ws)if(inside(t))',start)
        tail=tail[:start]+tail[end:]
        tail=engine.replace_once(tail,'if(argc!=8 && argc!=9)return 2;\n if(argc==9 && !read_grid(argv[8]))return 2;', 'if(argc!=8)return 2;')
    tail=engine.replace_once(tail,tag,'#include "link_ranges.hpp"\n'+tag+'\n if(violates_link_ranges(vertex))return true;\n'+orbit_check(model,rule)+orbit_check(model,secondary))
    cpp=native+tail
    if 'chord_types' in model:
        from mixed_strip import native_source
        cpp=native_source(cpp,engine.replace_once)
    with engine.ctx.workprec(192):
        links=engine.link_ranges(model['faces'])
    from strip.height_source import cover_with_height
    files={**cover_with_height(engine,cpp),'link_ranges.hpp':engine.link_header(links),'target.hpp':compiler.header(model),
           'witnesses.tsv':'','input.json':json.dumps({'faces':faces})+'\n',
           'model.json':json.dumps(model,indent=2)+'\n','rule.json':json.dumps(rule,indent=2)+'\n',
           'pivot-rule.json':json.dumps(secondary,indent=2)+'\n'}
    for name in ('interval_kernel.hpp','jet_kernel.hpp'):
        files[name]=(engine.KERNELS/name).read_text()
    if cycle:
        from strip.cycle import sources as frame_sources
        maps=sorted({tuple(g[v] for v in engine.FOLD_SLOTS) for g in engine.face_maps(model['faces'])})
        if engine.FOLD_SLOTS not in maps:raise ValueError('Missing identity strip map')
        rows=','.join('{'+','.join(map(str,r))+'}' for r in maps)
        files.update(frame_sources(engine,model,cpp,cycle))
        files['strip_maps.hpp']='static const int mapped_folds[][4]={'+rows+'};\n'
        files['transfer.hpp']=(engine.HERE/'transfer.hpp').read_text()
    from strip.star_scope import adapt
    return adapt(files,engine.replace_once)


def search(engine,compiler,faces,model,rule,out,seconds):
    import shutil
    from strip import terminal
    from relabeling import FaceAction
    if rule is not None:
        expected={tuple(q) for q in FaceAction(faces).pair_orbit(tuple(rule['pair']))}
        if (set(map(tuple,rule['orbit']))!=expected or tuple(rule['pair']) not in expected):
            raise ValueError('Representative orbit differs from the face action')
    files=sources(engine,compiler,faces,model,rule)
    mpath=out/'manifest.json'
    cxx=shutil.which(os.environ.get('CXX','c++'))
    if cxx is None:raise OSError('Missing C++ compiler')
    manifest=dict(schema='face-list-strip-orbit-v16-star',files={n:sha256(s.encode()).hexdigest() for n,s in files.items()},
                  source=engine.file_hash(Path(__file__)),compiler=subprocess.check_output([cxx,'--version'],text=True).splitlines()[0],
                  flags=engine.FLAGS)
    if mpath.exists():
        if json.loads(mpath.read_text())!=manifest or any(engine.file_hash(out/n)!=h for n,h in manifest['files'].items()):
            raise ValueError('Run differs in faces, rule, generated program or numerical model; use a new directory')
    else:
        if any(x.name!='.writer.lock' for x in out.iterdir()):raise ValueError('Use empty strip output')
        for n,s in files.items():(out/n).write_text(s)
        engine.write(mpath,manifest)
    cpfile=out/'checkpoint.json'
    cp=json.loads(cpfile.read_text()) if cpfile.exists() else None
    if cp and (cp!=json.loads((out/f"stage-{cp['stage']:04d}-commit.json").read_text()) or
               any(engine.file_hash(out/n)!=h for n,h in cp['evidence'].items()) or
               cp['frontier'] not in cp['evidence'] or sum(engine.frontier_info(out/cp['frontier']).values())!=cp['pending']):
        raise ValueError('Committed geometry evidence differs')
    terminal.ledger(out,cp)
    def result():
        done=bool(cp and cp['pending']==0)
        obj=dict(status='absent' if done else 'open',global_search_complete=done,accepted_count=0 if done else None,
                 reason='Every representative cell is excluded' if done else (terminal.reason(cp,seconds=seconds) or 'Representative cells remain'),
                 classification_status='provisional',independent_certificate_replay=False,
                 representative_rule=rule,pivot_rule=json.loads(files['pivot-rule.json']),
                 checkpoint=cp,manifest_sha256=engine.file_hash(mpath))
        engine.write(out/'result.json',obj);return obj
    if cp and (not cp['pending'] or terminal.reason(cp,seconds=seconds)):return result()
    exe=engine.executable(out,'cover',cxx)
    deadline=monotonic()+seconds if seconds else None
    while deadline is None or monotonic()<deadline:
        stage=cp['stage']+1 if cp else 1
        prefix=f'stage-{stage:04d}'
        depth=min(44,cp['depth']+4 if cp else 12)
        limit=min(len(model['steps']),cp['limit']+4 if cp else 4)
        budget=min(60,max(.001,deadline-monotonic())) if deadline else 60
        raw=out/(prefix+'.tsv');stats=out/(prefix+'.json')
        seed=out/cp['frontier'] if cp else 'root'
        cmd=[exe,str(depth),str(limit),str(budget),out/'witnesses.tsv',seed,raw,stats]
        subprocess.run(cmd,check=True)
        counts=json.loads(stats.read_text());levels=engine.frontier_info(raw)
        initial=cp['pending'] if cp else 32
        if counts['initial']!=initial or initial+3*counts['split']!=counts['excluded']+counts['pending'] or counts['pending']!=sum(levels.values()):
            raise ValueError('Incomplete strip cell accounting')
        previous=cp
        cp=dict(stage=stage,depth=depth,limit=limit,frontier=raw.name,pending=sum(levels.values()),filters=[],
                raw_cells=counts,command=list(map(str,cmd)),parent_frontier_sha256=engine.file_hash(seed) if previous else None,
                evidence={p.name:engine.file_hash(p) for p in [raw,stats]})
        terminal.record(cp,previous,counts,len(model['steps']),levels,seconds=seconds)
        terminal.ledger(out,cp,save=True)
        engine.write(out/(prefix+'-commit.json'),cp);engine.write(cpfile,cp)
        if not cp['pending']:return result()
        result()
        if terminal.reason(cp,seconds=seconds) or (cp.get('cap',{}).get('no_visits')):
            break
    return result()


def main():
    q=json.load(sys.stdin);faces=q['faces']
    sys.path.insert(0,str(STRIP14))
    import solve as engine
    compiler=engine.load_plan()
    if len({v for f in faces for v in f})>64:return None
    mixed=any(len(f) not in (3,5) for f in faces)
    if mixed:
        from mixed_strip import MixedCompiler
        compiler=MixedCompiler(compiler)
    try:model=compiler.compile(faces,q['rule']) if mixed else compiler.compile(faces)
    except (ValueError,AssertionError,KeyError,StopIteration):
        return None
    if sys.argv[1]=='plan':return info(faces,model)
    out=Path(q['out']);out.mkdir(parents=True,exist_ok=True)
    with (out/'.writer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return search(engine,compiler,faces,model,q['rule'],out,q['seconds'])


if __name__=='__main__':
    print(json.dumps(main()))
