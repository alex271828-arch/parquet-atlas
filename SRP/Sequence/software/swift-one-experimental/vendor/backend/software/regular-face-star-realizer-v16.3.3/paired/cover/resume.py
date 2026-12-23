"""Continue an unfinished dyadic two-fold search; never revisit discharged cells or root proofs."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
from time import monotonic

from .geometry import validate
from .search import (HERE,NATIVE,chart_sign,certificate_identity,distinct,filehash,finish,frontier,read,write)


def live_cells(parent,prior):
    """Recover the unresolved sheet masks, omitting exactly the groups already discharged."""
    base=parent/'base-frontier.tsv'
    if filehash(base)!=prior['source_frontier_sha256']:
        raise ValueError('Parent frontier changed')
    rows=frontier(base,prior['base_cover']['pending_cells'])
    live=set(rows)
    for group in prior['clusters']:
        if group['disposition']=='open':continue
        path=parent/(group['group']+'.tsv')
        if filehash(path)!=group['source_sha256']:
            raise ValueError('Parent group changed')
        members=frontier(path,group['source_count'])
        if not set(members)<=live:raise ValueError('Parent groups overlap')
        live.difference_update(members)
    if len(live)!=prior['unresolved_source_cells']:
        raise ValueError('Incomplete parent leaf accounting')
    return sorted(live)


def stage_source():
    # Inject *only* the starting frontier and the corresponding tree accounting
    # into the immutable original arithmetic producer. Require unique edits.
    src=(HERE/'square.cpp').read_text()
    changes={
        'if(argc!=5)':'if(argc!=6)',
        'todo.push_back({0,0,0,full});':'''{
  ifstream input(argv[5]);
  if(!input)return 4;
  Box b;
  while(input>>b.level>>b.x>>b.y>>b.masks){
    if(b.level<0||b.level>48||max(b.x,b.y)>=(1ULL<<b.level)||!b.masks)return 4;
    todo.push_back(b);
  }
  if(!input.eof())return 4;
  }
  const uint64_t initial=todo.size();''',
        '1+3*split_count!=removed+pending.size()':'initial+3*split_count!=removed+pending.size()',
    }
    for old,new in changes.items():
        if src.count(old)!=1:raise ValueError('Incompatible native stage driver')
        src=src.replace(old,new)
    return src


def resume_pairs(faces,selection,parent,out,*,depth=32,seconds=0):
    """Extend a prior open result into a fresh sibling destination with a bound lineage."""
    begin=monotonic()
    validate(faces,selection)
    identity=certificate_identity(faces,selection)
    parent=Path(parent).resolve();out=Path(out).resolve()
    if not math.isfinite(seconds) or seconds<0 or not 1<=depth<=48:
        raise ValueError('Invalid depth or seconds')
    prior=read(parent/'result.json')
    if prior['identity']!=identity:raise ValueError('Parent input or arithmetic changed')
    if prior['global_search_complete']:return prior
    if out.exists():raise ValueError('Use an unused continuation directory')
    cells=live_cells(parent,prior)
    if not cells:
        raise ValueError('Coverage is exhausted but roots still require separation')
    if any(d>depth for d,x,y,w in cells):
        raise ValueError('Continuation depth is below a source cell')
    out.parent.mkdir(parents=True,exist_ok=True)
    parent_hash=filehash(parent/'result.json')
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='.cover-stage-') as tmp:
        directory=Path(tmp)/'run';directory.mkdir()
        initial=directory/'source-frontier.tsv'
        initial.write_text(''.join('%d %d %d %d\n'%c for c in cells))
        source=directory/'resume-square.cpp';source.write_text(stage_source())
        exe=directory/'square'
        compiler=[os.environ.get('CXX','c++'),'-std=c++17','-O2','-fno-fast-math','-ffp-contract=off',
                  '-DFOLD_Y_SIGN='+str(chart_sign()),'-I',str(NATIVE),'-I',str(HERE),str(source),'-o',str(exe)]
        subprocess.run(compiler,check=True)
        raw=directory/'stage.json'
        remaining=max(.001,seconds-(monotonic()-begin)) if seconds else 0
        cmd=[str(exe),str(depth),str(remaining),str(directory/'base-frontier.tsv'),str(raw),str(initial)]
        subprocess.run(cmd,check=True)
        stage=read(raw)
        if len(cells)+3*stage['split']!=stage['resolved_cells']+stage['pending_cells']:
            raise ValueError('Native continuation accounting failed')
        cumulative=dict(stage)
        old=prior['base_cover']
        cumulative['split']+=old['split']
        cumulative['resolved_cells']+=old['resolved_cells']+old['pending_cells']-len(cells)
        cumulative['visited']+=old['visited']
        if 1+3*cumulative['split']!=cumulative['resolved_cells']+cumulative['pending_cells']:
            raise ValueError('Full-domain continuation accounting failed')
        write(directory/'base.json',cumulative)
        (directory/'base.json.roots').write_bytes((directory/'stage.json.roots').read_bytes())
        # This private scratch result describes only *new* roots. The published
        # result is not complete until we restore and separate the parent's roots.
        new=finish(faces,selection,directory,depth,seconds,begin,identity,compiler,cmd)
        new['roots']=prior['roots']+new['roots']
        new['root_count']=len(new['roots'])
        new['pairwise_distinct']=distinct(new['roots'])
        new['global_search_complete']=new['unresolved_source_cells']==0 and new['pairwise_distinct']
        new['proof_gaps']=[] if new['global_search_complete'] else ['unresolved cells or overlapping root boxes']
        new['continuation']=dict(parent=str(parent/'result.json'),parent_sha256=parent_hash,
                                 initial_cells=len(cells),source_frontier_sha256=filehash(initial),
                                 retained_roots=len(prior['roots']),stage_counts=stage,
                                 native_source_sha256=filehash(source),driver_sha256=filehash(Path(__file__)))
        new['cumulative_seconds']=prior.get('cumulative_seconds',prior['seconds'])+new['seconds']
        # Endgames were compiled in scratch. The files survive under their original basenames.
        write(directory/'result.json',new)
        directory.rename(out)
    return new


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True);p.add_argument('--selection',type=Path,required=True)
    p.add_argument('--parent-cover',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--depth',type=int,default=32);p.add_argument('--seconds',type=float,default=0)
    a=p.parse_args();raw=read(a.input)
    r=resume_pairs(raw['faces'] if isinstance(raw,dict) else raw,read(a.selection),
                   a.parent_cover,a.out,depth=a.depth,seconds=a.seconds)
    print(json.dumps({k:r[k] for k in ('global_search_complete','root_count','unresolved_source_cells')}))
