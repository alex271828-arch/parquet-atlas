"""Exhaust a freshly selected two-contact spatial chart from its entire seed domain."""
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
from time import monotonic

from .geometry import digest, validate
from .precise import evaluate, finish_box
from ..refine import distinct, refine_root

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parents[2]/'regular-face-staged-runner-adaptive-v7/native'
STAGES = ('square','cluster','circle')


def read(path):
    return json.loads(path.read_text())


def filehash(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path,data):
    tmp=path.with_name(path.name+'.new')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)


def qstr(box):
    return [[str(a),str(b)] for a,b in box]


def cell_bounds(cells):
    return [(min(Q(c[axis],2**c[0]) for c in cells),
             max(Q(c[axis]+1,2**c[0]) for c in cells)) for axis in (1,2)]


def witnesses(path,group=None):
    records=[]
    for line in path.read_text().splitlines():
        a=line.split()
        if len(a)!=13:
            raise ValueError('Incomplete Krawczyk record')
        d,x,y,word=map(int,a[:4]);norm=float(a[4])
        if not 0<=d<=48 or min(x,y)<0 or max(x,y)>=2**d or not 0<=word<32 or not 0<=norm<1:
            raise ValueError('Invalid Krawczyk record')
        box=cell_bounds(group or [(d,x,y,1<<word)])
        # The producer prints binary64 endpoints and inverses at 17 significant digits.
        img=[[Q.from_float(float(a[i])),Q.from_float(float(a[i+1]))] for i in (5,7)]
        if not all(lo<l<=h<hi for (lo,hi),(l,h) in zip(box,img)):
            raise ValueError('Image does not lie strictly inside its certified parent')
        records.append(dict(word=word,compact_intervals=qstr(box),compact_image=qstr(img),
                            norm_upper=str(Q.from_float(norm)),preconditioner=[[a[9],a[10]],[a[11],a[12]]],
                            certificate=path.name))
    return records


def frontier(path, expected):
    rows=[tuple(map(int,line.split())) for line in path.read_text().splitlines()]
    if len(rows)!=expected or len({r[:3] for r in rows})!=len(rows):
        raise ValueError('Frontier rows are missing or repeated')
    for d,x,y,w in rows:
        if not (0<=d<=48 and min(x,y)>=0 and max(x,y)<2**d and 0<w<=0xffffffff):
            raise ValueError('Invalid dyadic frontier row')
    return rows


def components(rows):
    """Connected bounding clusters are calculated from today's search alone."""
    left={(x,y):(d,x,y,w) for d,x,y,w in rows}
    while left:
        _,first=left.popitem()
        stack=[first];group=[]
        while stack:
            q=stack.pop();group.append(q);_,x,y,_=q
            for i in (-1,0,1):
                for j in (-1,0,1):
                    neighbor=left.pop((x+i,y+j),None)
                    if neighbor:stack.append(neighbor)
        yield group


def chart_sign():
    sign=int(os.environ['SRP_PAIRED_CHART_SIGN'])
    if sign not in (-1,1):raise ValueError('Expected a signed contact chart')
    return sign


def compilation(stage,out):
    return [os.environ.get('CXX','c++'),'-std=c++17','-O2','-ffp-contract=off','-fno-fast-math',
            '-DFOLD_Y_SIGN='+str(chart_sign()),'-I',str(NATIVE),str(HERE/(stage+'.cpp')),'-o',str(out/stage)]


def certificate_identity(faces,selection):
    files=[HERE/f for f in ('square.cpp','seed_crossing.hpp','cluster.cpp','circle.cpp','precise.py','geometry.py','search.py')]
    files+=[NATIVE/'interval_kernel.hpp',NATIVE/'jet_kernel.hpp',HERE.parent/'refine.py']
    return dict(faces_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                selection_sha256=digest(selection),second_fold_sign=chart_sign(),file_sha256={str(f):filehash(f) for f in files})


def finish(faces,selection,out,depth,seconds,began,identity,compile_cmd,square_cmd):
    base=read(out/'base.json')
    if 1+3*base['split']!=base['resolved_cells']+base['pending_cells']:
        raise ValueError('Source square conservation failed')
    pending=frontier(out/'base-frontier.tsv',base['pending_cells'])
    roots=witnesses(out/'base.json.roots')
    if len(roots)!=base['certified_sheet_boxes']:
        raise ValueError('Incomplete regular-root ledger')

    logs=[];commands=[compile_cmd,square_cmd]
    live=len(pending)
    deadline=began+seconds if seconds else math.inf
    def run(args,check=False):
        commands.append(list(map(str,args)))
        if monotonic()>=deadline:raise subprocess.TimeoutExpired(args,seconds)
        return subprocess.run(list(map(str,args)),check=check,
                              timeout=max(.001,deadline-monotonic()) if seconds else None)
    if pending and all(q[0]==depth for q in pending):
        compiled=set()
        def exe(stage):
            if stage not in compiled:
                run(compilation(stage,out),True);compiled.add(stage)
            return out/stage
        for j,group in enumerate(components(pending)):
            name=f'group-{j}';file=out/(name+'.tsv')
            file.write_text(''.join('%d %d %d %d\n'%q for q in group))
            row=dict(group=name,source_count=len(group),source_sha256=filehash(file),
                     bounds=qstr(cell_bounds(group)),disposition='open')
            logs.append(row)
            try:
                masks={q[3] for q in group}; record=None
                if len(masks)==1 and next(iter(masks)).bit_count()==1:
                    prefix=out/(name+'-joint')
                    trial=run([exe('cluster'),file,prefix])
                    if trial.returncode==0:
                        evidence=read(prefix.with_suffix('.json'))
                        if evidence['contained_cells']!=len(group) or not evidence['krawczyk_unique']:
                            raise ValueError('Incomplete cluster certificate')
                        record,=witnesses(prefix.with_suffix('.roots'),group)
                    elif trial.returncode==7:
                        # Higher-order enclosure is tried on the newly detected cluster,
                        # without supplying a root center or a discovery sample.
                        try: proof=finish_box(group,'proper')
                        except (ValueError,ZeroDivisionError,ArithmeticError): proof=None
                        if proof:
                            path=out/(name+'-precise.json');write(path,proof)
                            record=dict(word=proof['word'],compact_intervals=proof['compact_cell_exact'],
                                        certificate=path.name,norm_upper=proof['norm_upper'])
                    else:
                        raise ValueError(f'Cluster solver exited {trial.returncode}')
                if record is not None:
                    roots.append(record);row['disposition']='one root';live-=len(group);continue
                # If the original pivot is weak, cover the complete circle of the
                # first trilaterated vertex and impose its third sphere again.
                prefix=out/(name+'-circle')
                run([exe('circle'),file,'22',prefix],True)
                evidence=read(prefix.with_suffix('.json'))
                if evidence['source_cells']!=len(group) or evidence['angular_nodes']!=2*(evidence['excluded_leaves']+evidence['pending'])-2:
                    raise ValueError('Incomplete sphere-circle coverage')
                if evidence['empty'] and evidence['pending']==0:
                    if prefix.with_suffix('.open').stat().st_size:
                        raise ValueError('Inconsistent angular frontier')
                    row['disposition']='empty on alternate sphere circle';live-=len(group)
            except subprocess.TimeoutExpired:
                row['reason']='time allowance on endgame';break
    records=[]
    for q in roots:
        record=refine_root(q,evaluate)
        records.append(record)
    separated=distinct(records)
    exact=live==0 and separated
    result=dict(identity=identity,faces_sha256=identity['faces_sha256'],selection_sha256=identity['selection_sha256'],
                formula_sha256=identity['file_sha256'][str(HERE/'square.cpp')],seed_edges=selection['seed_edges'],
                representative='first tangent nonnegative up to global reflection; second sign recorded separately',
                second_fold_sign=chart_sign(),proper_contacts=[selection['roles'][r] for r in ('base1','base3','terminal')],
                signed_height_order=[selection['roles'][r] for r in ('bridge','first_left','first_right','second_left','second_right')],
                source_cells=1,initial_sheet_words=32,base_cover=base,unresolved_source_cells=live,source_frontier_sha256=filehash(out/'base-frontier.tsv'),
                clusters=logs,roots=records,root_count=len(records),pairwise_distinct=separated,
                global_search_complete=exact,scope='exhaustion of necessary patch closure pairs, not full-body admissibility',
                proof_gaps=[] if exact else ['incomplete seed cover or indistinguishable pairs'],
                seconds=monotonic()-began,commands=commands,classification_status='provisional',independent_certificate_replay=False)
    write(out/'result.json',result)
    return result


def enumerate_pairs(faces,selection,out,*,depth=30,seconds=0):
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    if not math.isfinite(seconds) or seconds<0 or not 1<=depth<=48:raise ValueError('Invalid cover limits')
    validate(faces,selection)
    identity=certificate_identity(faces,selection)
    if (out/'result.json').is_file():
        old=read(out/'result.json')
        if old.get('identity')!=identity:raise ValueError('Input, spatial formula or implementation changed')
        return old
    if any(out.iterdir()):
        raise ValueError('Use a fresh destination for the original full-domain cover')
    start=monotonic()
    cmd=compilation('square',out);subprocess.run(cmd,check=True)
    remaining=max(.001,seconds-(monotonic()-start)) if seconds else 0
    search=[str(out/'square'),str(depth),str(remaining),str(out/'base-frontier.tsv'),str(out/'base.json')]
    subprocess.run(search,check=True)
    return finish(faces,selection,out,depth,seconds,start,identity,cmd,search)
