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
V13 = HERE.parents[1] / 'regular-face-panel-folder-v13'
sys.path.insert(0, str(V13))
from schedule import PanelCore, V12
from compiler import compile_system, equation_text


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


def pivot_certificates(faces, heights):
    """Prove that each three-sphere construction has noncollinear centers in a proper body."""
    specs={}
    for face in faces:
        n=len(face)
        for i,v in enumerate(face):
            for j in range(i):
                k=min(i-j,n-i+j)
                # Every unit edge has the same radius, regardless of polygon size.
                specs.setdefault(tuple(sorted((v,face[j]))), (0,1) if k==1 else (n,k))
    def chord(a,b):
        return specs.get(tuple(sorted((a,b))))
    def square(kind):
        if kind==(0,1):return arb(1)
        n,k=kind
        return ((arb.pi()*k/n).sin()/(arb.pi()/n).sin())**2
    proofs=[]
    with ctx.workprec(192):
        for h in heights:
            v, centers=h['vertex'],h['centers']
            if len(centers)!=3 or len(set([*centers,v]))!=4:raise ValueError('Invalid lift labels')
            radii=[chord(v,a) for a in centers]
            if None in radii:raise ValueError('Missing prescribed lift radius')
            record=dict(vertex=v,centers=centers,radius_types=radii)
            if len(set(radii))==1:
                # A line meets a sphere in at most two distinct points.
                record['reason']='three distinct labels on one sphere'
            elif any(set(centers)<=set(f) for f in faces):
                record['reason']='three corners of one regular panel'
            else:
                a,b,c=centers
                sides=[chord(a,b),chord(a,c),chord(b,c)]
                if None not in sides:
                    aa,bb,cc=map(square,sides)
                    gram=aa*bb-((aa+bb-cc)/2)**2
                    if gram>0:record.update(reason='positive fixed triangle Gram determinant',gram=str(gram))
                for k,center in enumerate(centers):
                    if 'reason' in record:break
                    i,j=(k+1)%3,(k+2)%3
                    side=chord(center,centers[i])
                    if side is None or side!=chord(center,centers[j]):continue
                    # Collinearity and distinctness put center at the midpoint
                    # of the other two anchors. Apply the parallelogram identity.
                    gap=(square(radii[i])+square(radii[j])-2*(square(radii[k])+square(side)))
                    if not gap.contains(0):
                        record.update(reason='fixed distances contradict the collinear midpoint identity',
                                      midpoint=center,side_type=side,squared_distance_gap=str(gap))
            record['proved']='reason' in record
            proofs.append(record)
    return proofs


class Fiber:
    def __init__(self, model, faces, *, conditional=True, first_uncertified_step=None, regular_from_level=None):
        self.model = model
        self.conditional = conditional
        self.hs = model['heights']
        # Below this level every uncertain guard must be separated by intervals.
        # At the transition all remaining three-sphere pivots have geometric proofs.
        self.regular_from_level = 0
        if conditional:
            self.regular_from_level = len(self.hs)+1 if regular_from_level is None else regular_from_level
        self.stages = [[] for _ in range(len(self.hs)+1)]
        self.tests = [[] for _ in self.stages]
        self.prefix_chords = [[] for _ in self.stages]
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
            # step is the later arrival of the two actual endpoints. Gate depth
            # alone is unsafe: 0/G can simplify to a constant at an earlier depth.
            if first_uncertified_step is not None and row['step'] < first_uncertified_step:
                a,b = row['lhs'],row['rhs']
                self.prefix_chords[max(depth[a],depth[b])].append((a,b))
            if 'norm' in row:
                self.tests[depth[row['norm']]].append(('=',row['norm'],0))

    def evaluate(self, angles, level, prefix, leaves, deadline, pivot=None):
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
                    if op=='/':pivot=i
                    value = None
                elif op=='+': value = a+b
                elif op=='-': value = a-b
                elif op=='*': value = a*b
                elif op=='/':
                    if b.contains(0):
                        pivot=i
                        value=None
                    else:
                        value=a/b
                else: raise ValueError('Unsupported geometry gate '+op)
            y[i] = value if value is not None and value.is_finite() else None
        for relation,a,b in self.tests[level]:
            if relation=='>' and (y[a] is None or y[b] is None or not y[a]>y[b]):
                pivot=a
        for a,b in self.prefix_chords[level]:
            if y[a] is not None and y[b] is not None and not y[a].overlaps(y[b]):
                leaves.append(dict(prefix=prefix,reason='pre-pivot face chord',test=['=',a,b]))
                return False
        guarded = level < self.regular_from_level
        if guarded and pivot is not None:
            # A symbolic simplification such as 0/G -> 0 need not preserve
            # coordinates at G=0. Keep the full prefix, including that locus.
            leaves.append(dict(prefix=prefix,reason='unresolved reconstruction pivot',pivot=pivot))
            return True
        if guarded:
            # Do not use an identity simplified through a later pivot until
            # every denominator on the signed construction has been justified.
            tests=(test for stage in self.tests for test in stage) if level==len(self.hs) else ()
        elif level==self.regular_from_level:
            # Previously deferred identities are safe on this prefix now.
            tests=(test for stage in self.tests[:level+1] for test in stage)
        else:
            tests=self.tests[level]
        for relation,a,b in tests:
            if relation=='=' and y[a] is not None and y[b] is not None and not y[a].overlaps(y[b]):
                leaves.append(dict(prefix=prefix,reason='metric equation or guard',test=[relation,a,b]))
                return False
        if level==len(self.hs):
            leaves.append(dict(prefix=prefix,reason='unresolved extension',pivot=pivot))
            return True
        h = self.hs[level]
        rad = y[h['radicand']]
        if rad is not None and rad<0:
            leaves.append(dict(prefix=prefix,reason='negative sphere height',gate=h['radicand']))
            return False
        height = rad.nonnegative_part().sqrt() if rad is not None else None
        possible=False
        for sign in (1,-1):
            y[h['node']] = sign * height if height is not None else None
            if self.evaluate(angles,level+1,prefix+[sign],leaves,deadline,pivot):
                possible=True
                if deadline is not None and monotonic()>=deadline:
                    break
        return possible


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
           HERE.parents[1]/'regular-face-algebraic-v10/frames/holonomy.py']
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
        previous=json.loads(prior.read_text()) if prior.exists() else {}
        if previous.get('global_search_complete'):
            return previous
        from .exact_fiber import saved_items
        saved=saved_items(out)
        def publish(items,complete,reason,**stats):
            if saved and not items:
                items=saved
                if complete:
                    complete=False
                    reason='saved admissible bodies disagree with an empty interval result'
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
        certificates=pivot_certificates(faces,model['heights'])
        write(out/'sphere-pivots.json',certificates)
        write(out/'schedule.json',plan)
        write(out/'closure-model.json',model)
        (out/'equations.txt').write_text(equation_text(model))
        logs = []
        pending = []
        with ctx.workprec(256):
            unproved = [(level,h['step']) for level,(h,c) in enumerate(zip(model['heights'],certificates),1)
                        if not c['proved']]
            fiber = Fiber(model,faces,conditional=bool(unproved),
                          first_uncertified_step=min((step for _,step in unproved),default=None),
                          regular_from_level=max((level for level,_ in unproved),default=0))
            for index,root in enumerate(roots):
                # Starting-span reflection and target edge traversal can only
                # alter the signs. Checking both choices per angle is a superset.
                for signs in product((1,-1),repeat=len(order)):
                    intervals = [signed_interval(root['intervals'][axis],s) for axis,s in zip(order,signs)]
                    intervals = [[str(lo),str(hi)] for lo,hi in intervals]
                    leaves=[]
                    possible = fiber.evaluate([circle(tuple(map(Fraction,p))) for p in intervals],0,[],leaves,deadline)
                    row=dict(root=index,signs=signs,intervals=intervals,pending=possible,leaves=leaves)
                    logs.append(row)
                    if possible:pending.append(row)
        write(out/'box-dispositions.json',logs)
        info = dict(local_roots=len(roots), signed_boxes=len(logs), interval_pending=len(pending),
                    sphere_pivots_sha256=file_sha(out/'sphere-pivots.json'),
                    signed_heights=len(model['heights']),source_axis_order=order,seed_folds=plan['seed_folds'],
                    dispositions_sha256=file_sha(out/'box-dispositions.json'))
        if not pending:
            return publish([],True,'all signed whole-body extensions excluded',**info)
        singular_counts=[sum(leaf['reason']=='unresolved reconstruction pivot' for leaf in box['leaves'])
                         for box in pending]
        singular=sum(singular_counts)
        info.update(pivot_pending_boxes=sum(n>0 for n in singular_counts),pivot_pending_prefixes=singular)
        if singular:
            info['continuation']=('Use --seconds N in this run to search for regular realizations, or '
                                  '--cartesian with a fresh --out to cover the unresolved pivots.')
        if previous.get('regular_search_complete') and previous.get('dispositions_sha256')==info['dispositions_sha256'] and singular:
            info['regular_search_complete']=True
            info['continuation']='Use --cartesian with a fresh --out to cover the unresolved pivots.'
            return publish(saved,False,'regular fibers exhausted; unresolved sphere pivots remain',**info)
        if not exact or (deadline is not None and monotonic()>=deadline):
            return publish(saved,False,'whole-body extensions remain undecided',**info)
        if singular and deadline is None:
            return publish(saved,False,'regular search deferred because unresolved sphere pivots prevent completeness',**info)
        message=(f'Searching exact regular fold fibers in {len(pending)} pending boxes '
                 f'({singular} unresolved pivot prefixes).')
        print(message,file=sys.stderr,flush=True)
        publish(saved,False,message,regular_search_complete=False,**info)
        from .exact_fiber import solve_remaining
        items,regular_complete,reason=solve_remaining(faces,model,pending,deadline,out)
        info.update(regular_search_complete=regular_complete,regular_search_reason=reason)
        if singular:
            if regular_complete:
                info['continuation']='Use --cartesian with a fresh --out to cover the unresolved pivots.'
            reason=f'{reason}; unresolved sphere pivots remain'
        return publish(items,regular_complete and not singular,reason,**info)
