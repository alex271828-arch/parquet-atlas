"""Extend automatic patch roots through every face of the input sphere."""
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import fcntl
import json
import math
from pathlib import Path
import sys
from time import monotonic

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
V13 = HERE.parent / 'regular-face-panel-folder-v13'
sys.path.insert(0, str(V13))
from schedule import PanelCore, V12
from compiler import compile_system, equation_text
sys.path.append(str(HERE.parent / 'regular-face-structural-v11'))
from signs import forbidden_pairs, topology


def digest(obj):
    return sha256(json.dumps(obj, separators=(',', ':')).encode()).hexdigest()


def file_sha(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path, obj):
    tmp = path.with_suffix(path.suffix+'.new')
    tmp.write_text(json.dumps(obj, indent=2)+'\n')
    tmp.replace(path)


def schedule_on_edges(faces, edges):
    """Find a finite whole-body walk using a permutation or subset of the supplied angles."""
    graph = PanelCore(faces, allow_triangles=True)
    graph.core = graph.available
    labels = {v:i for i,v in enumerate(graph.labels)}
    for order in permutations(range(len(edges))):
        for i, face in graph.faces.items():
            known = graph.close(face)
            steps = []
            for axis in order:
                if known == graph.available:
                    break
                e = tuple(sorted(labels[v] for v in edges[axis]))
                step = next((b for a,b,k in graph.hinges if k == e and graph.faces[a] <= known
                             and graph.faces[b] - known), None)
                if step is None:
                    break
                steps.append(axis)
                known = graph.close(known | graph.faces[step])
            if known == graph.available:
                p = dict(complete=True, face=i, seed_folds=[edges[a] for a in steps])
                p['witness'] = graph.witness(p)
                if p['witness']['reached_vertices'] != len(graph.available):
                    raise ValueError('Incomplete reconstruction witness')
                return steps,p
    return None


def determinant(u,v,w):
    return (u[0]*(v[1]*w[2]-v[2]*w[1])
            +u[1]*(v[2]*w[0]-v[0]*w[2])
            +u[2]*(v[0]*w[1]-v[1]*w[0]))


class HingeChecks:
    """Necessary local strict-exposure tests in either orientation of the body."""
    def __init__(self, faces):
        faces,stars,edges = topology(faces)
        arcs = {(v,f[(i+1)%len(f)]): f for f in faces for i,v in enumerate(f)}
        self.hinges = [(a,b,[c for c in arcs[a,b] if c not in (a,b)],
                        [d for d in arcs[b,a] if d not in (a,b)]) for a,b in edges]
        self.forced = set()
        for v,star in stars.items():
            sizes = tuple(len(faces[i]) for _,_,i in star)
            if len(star)==3 or sizes in ((3,5,3,5),(5,3,5,3)):
                self.forced.update(tuple(sorted((v,w))) for w,_,_ in star)
        self.forbidden = sorted(forbidden_pairs(faces, stars))

    def reject(self, pts):
        failed = [set(),set()]
        for a,b,left,right in self.hinges:
            if a not in pts or b not in pts:
                continue
            c = next((v for v in left if v in pts), None)
            d = next((v for v in right if v in pts), None)
            if c is None or d is None:
                continue
            edges = [tuple(x-y for x,y in zip(pts[j],pts[a])) for j in (b,c,d)]
            h = determinant(*edges)
            if h <= 0:
                failed[0].add((a,b))
            if h >= 0:
                failed[1].add((a,b))
        reasons=[]
        for wrong in failed:
            forced = self.forced & wrong
            if forced:
                reasons.append(dict(forced_edge=min(forced)))
                continue
            pair = next((p for p in self.forbidden if all(e in wrong for e in p)), None)
            if pair is None:
                return None
            reasons.append(dict(forbidden_pair=pair))
        return reasons


class Fiber:
    def __init__(self, model, faces):
        self.model = model
        self.hinges = HingeChecks(faces)
        self.hs = model['heights']
        self.stages = [[] for _ in range(len(self.hs)+1)]
        self.tests = [[] for _ in self.stages]
        self.points = [[] for _ in self.stages]
        self.y = [None]*len(model['nodes'])
        self.constants = {'corner_'+str(n):1/(arb.pi()/int(n)).tan() for n in model['corner_constants']}
        depth = []
        heights = {h['node']:j+1 for j,h in enumerate(self.hs)}
        for i,(op,*args) in enumerate(model['nodes']):
            if i in heights:
                level = heights[i]
                if self.hs[level-1]['radicand'] >= i or depth[self.hs[level-1]['radicand']] >= level:
                    raise ValueError('Nontriangular height dependency')
            else:
                if op in ('int','var','seedcos','seedsin'):
                    level = 0
                else:
                    level = max(depth[k] for k in args)
                self.stages[level].append((i,op,args))
            depth.append(level)
        for relation,a,b in model['assertions']:
            if relation not in ('=','>'):
                raise ValueError('Unsupported closure relation')
            self.tests[max(depth[a],depth[b])].append((relation,a,b))
        if model['nodes'][0] != ('int',0) and model['nodes'][0] != ['int',0]:
            raise ValueError('Expected exact zero gate')
        for row in model['closures']:
            if 'norm' in row:
                self.tests[depth[row['norm']]].append(('=',row['norm'],0))
        for v,coord in zip(model['labels'],model['positions']):
            self.points[max(depth[i] for i in coord)].append((v,coord))

    def evaluate(self, angles, level, prefix, known, leaves, deadline):
        if deadline is not None and monotonic() >= deadline:
            leaves.append(dict(prefix=prefix,reason='time allowance'))
            return True
        y = self.y
        for i,op,args in self.stages[level]:
            if op=='int':
                value = arb(args[0])
            elif op=='var':
                value = self.constants[args[0]]
            elif op in ('seedcos','seedsin'):
                value = angles[args[0]][op=='seedsin']
            else:
                a,b = (y[g] for g in args)
                if a is None or b is None:
                    value = None
                elif op=='+': value = a+b
                elif op=='-': value = a-b
                elif op=='*': value = a*b
                elif op=='/': value = None if b.contains(0) else a/b
                else: raise ValueError('Unsupported geometry gate '+op)
            y[i] = value if value is not None and value.is_finite() else None
        for relation,a,b in self.tests[level]:
            if y[a] is None or y[b] is None:
                continue
            if (relation=='=' and not y[a].overlaps(y[b])) or (relation=='>' and y[a]<=y[b]):
                leaves.append(dict(prefix=prefix,reason='metric equation or guard',test=[relation,a,b]))
                return False
        points = dict(known)
        for vertex,coord in self.points[level]:
            if all(y[g] is not None for g in coord):
                points[vertex] = tuple(y[g] for g in coord)
        violation = self.hinges.reject(points)
        if violation:
            leaves.append(dict(prefix=prefix,reason='coherent hinge orientation',witness=violation))
            return False
        if level==len(self.hs):
            leaves.append(dict(prefix=prefix,reason='unresolved extension'))
            return True
        h = self.hs[level]
        rad = y[h['radicand']]
        if rad is not None and rad<0:
            leaves.append(dict(prefix=prefix,reason='negative sphere height',gate=h['radicand']))
            return False
        height = rad.nonnegative_part().sqrt() if rad is not None else None
        for sign in (1,-1):
            y[h['node']] = sign * height if height is not None else None
            if self.evaluate(angles,level+1,prefix+[sign],points,leaves,deadline):
                return True
        return False


def signed_interval(pair,sign):
    if sign == 1:
        return tuple(map(Fraction,pair))
    lo,hi = map(Fraction,pair)
    return -hi,-lo


def ball(q):
    return arb(q.numerator)/q.denominator


def circle(pair):
    lo,hi = pair
    t = ball(lo).union(ball(hi))
    # Explicitly square the absolute value for intervals crossing zero.
    square = abs(t)**2
    return (1-square)/(1+square),2*t/(1+square)


def projected_axes(pending, n):
    """Cover each remaining signed tangent sector on the two compact charts."""
    result=[]
    for axis in range(n):
        by_chart = [set(),set()]
        for box in pending:
            lo,hi = map(Fraction,box['intervals'][axis])
            one = Fraction(1)
            l,r = max(lo,-one),min(hi,one)
            if l<=r: by_chart[0].add((l,r))
            for a,b in ((lo,min(hi,-one)),(max(lo,one),hi)):
                if a<=b: by_chart[1].add((one/b,one/a))
        rows=[]
        for chart,segments in enumerate(by_chart):
            merged=[]
            for lo,hi in sorted(segments):
                if merged and lo<=merged[-1][1]:
                    merged[-1][1]=max(merged[-1][1],hi)
                else:
                    merged.append([lo,hi])
            rows.extend([chart,str(lo),str(hi)] for lo,hi in merged)
        result.append(rows)
    return result


def extend(faces, cover, out, *, seconds=0, exact=True):
    """Test every body above the newly generated patch cover, without any saved spectrum."""
    started = monotonic()
    if seconds<0 or not math.isfinite(seconds):raise ValueError('Invalid time allowance')
    deadline = started+seconds if seconds else None
    path = Path(cover).resolve()
    contents = path.read_bytes()
    raw = json.loads(contents)
    if raw['faces_sha256'] != digest(faces):
        raise ValueError('The cover belongs to a different face list')
    if not raw['global_search_complete'] or raw['unresolved_source_cells']!=0:
        raise ValueError('The patch cover has unresolved source cells')
    roots = raw['roots']
    edges = raw['seed_edges']
    if not isinstance(roots,list) or len(edges) not in (1,2):
        raise ValueError('Unsupported local fold cover')
    if 'root_count' in raw and raw['root_count']!=len(roots):
        raise ValueError('The cover omitted local roots')
    for root in roots:
        if len(root['intervals'])!=len(edges) or any(len(p)!=2 or Fraction(p[0])>Fraction(p[1]) for p in root['intervals']):
            raise ValueError('Invalid fold box')
    out = Path(out).resolve()
    out.mkdir(parents=True,exist_ok=True)
    cert = sha256(contents).hexdigest()
    dependency_paths = [Path(__file__),V13/'compiler.py',V12/'experiments/panel-strategy/incidence.py',
           V12/'experiments/pentagon-fragment/fold_fragment.py',V12/'experiments/contact-algebra/contact_bridge.py',
           HERE.parent/'regular-face-structural-v11/signs.py',HERE.parent/'regular-face-algebraic-v10/frames/holonomy.py']
    identity = dict(faces_sha256=digest(faces),cover_sha256=cert,
                    code_sha256=digest([file_sha(p) for p in dependency_paths]))
    with (out/'.writer.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        manifest = out/'manifest.json'
        if manifest.exists() and json.loads(manifest.read_text()) != identity:
            raise ValueError('Input, proof or extension code changed. Use a fresh output directory.')
        if not manifest.exists() and any(p.name!='.writer.lock' for p in out.iterdir()):
            raise ValueError('Use a fresh extension directory')
        write(manifest,identity)
        prior = out/'result.json'
        if prior.exists() and json.loads(prior.read_text())['global_search_complete']:
            return json.loads(prior.read_text())
        def publish(items,complete,reason,**stats):
            listing = out/'realizations.json'
            write(listing,dict(count_is_complete=complete,realizations=items))
            result = dict(status=('enumerated' if items else 'absent') if complete else 'open',
                          reason=reason,accepted_count=len(items) if complete or items else None,
                          global_search_complete=complete,classification_status='provisional',
                          independent_certificate_replay=False,realizations_file=str(listing),
                          cover_file=str(path),seconds=monotonic()-started,**identity,**stats)
            write(prior,result)
            return result
        if not roots:
            return publish([],True,'the necessary fragment has no roots',local_roots=0)
        selected = schedule_on_edges(faces,edges)
        if selected is None:
            return publish([],False,'no complete whole-body schedule on these folds',local_roots=len(roots))
        order,plan = selected
        model = compile_system(faces,plan)
        write(out/'schedule.json',plan)
        write(out/'closure-model.json',model)
        (out/'equations.txt').write_text(equation_text(model))
        logs = []
        pending = []
        with ctx.workprec(256):
            fiber = Fiber(model,faces)
            for index,root in enumerate(roots):
                # Starting-span reflection and target edge traversal can only
                # alter the signs. Checking both choices per angle is a superset.
                for signs in product((1,-1),repeat=len(order)):
                    intervals = [signed_interval(root['intervals'][axis],s) for axis,s in zip(order,signs)]
                    intervals = [[str(lo),str(hi)] for lo,hi in intervals]
                    leaves=[]
                    possible = fiber.evaluate([circle(tuple(map(Fraction,p))) for p in intervals],0,[],{},leaves,deadline)
                    row=dict(root=index,signs=signs,intervals=intervals,pending=possible,leaves=leaves)
                    logs.append(row)
                    if possible:pending.append(row)
        write(out/'box-dispositions.json',logs)
        info = dict(local_roots=len(roots), signed_boxes=len(logs), interval_pending=len(pending),
                    signed_heights=len(model['heights']),source_axis_order=order,seed_folds=plan['seed_folds'],
                    dispositions_sha256=file_sha(out/'box-dispositions.json'))
        if not pending:
            return publish([],True,'all signed whole-body extensions excluded',**info)
        if not exact or (deadline is not None and monotonic()>=deadline):
            return publish([],False,'whole-body extensions remain undecided',**info)
        from roots import enumerate_roots
        limit=max(1e-6,deadline-monotonic()) if deadline is not None else 0
        tested=enumerate_roots(faces,model,out/'exact',seconds=limit,cover=projected_axes(pending,len(order)))
        items=json.loads(Path(tested['realizations_file']).read_text())['realizations']
        info['exact_result_file']=str(out/'exact/result.json')
        return publish(items,tested['global_search_complete'],tested['status'],**info)
