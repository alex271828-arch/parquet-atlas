"""Necessary interval cover before one-circle symbolic compilation.

Prepare exact seed/frame/face constants once. Cells use Arb only and can prove
absence, never existence, finite image, admissibility, or body completion.
"""
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations
import json
from pathlib import Path
import sys
from time import monotonic
from flint import arb, ctx
import precompile_four_sphere as F
import precompile_affine as AF
import precompile_crossing as X
import precompile_kernel as K
import precompile_coincidence as CN
import precompile_secant as S
import precompile_panel_secants as PS
import precompile_height_slices as HS
import precompile_contact as PC
import precompile_contact_lowering as CL
import precompile_proximity as PR
import precompile_near_faces as NF
import precompile_height as HB
import precompile_relative_pieces as RP

SCHEMA='normal-precompile-circle-cover-v7'
PINS={'runtime.py':'f8cec4bd7e1b74da1725a8e624bb5f74bdfae03637f14da86b4887f1f6bd6f2f',
      'geometry.py':'d53ae146921419bacf151a7cfe474a4fd0b81622fb92d2902177ce4b72a79122',
      'metric.py':'55c1b9a71e119a901260f1406fda917224094402db191182362e81c8c292f85d',
      'planning.py':'ce404370937d73847aa8cf107879e8cc241b18e3dcf22bc284dc8743a43b3c45'}


def _json(value):return json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False)
def _digest(value):return sha256(_json(value).encode()).hexdigest()
def _hash(path):return sha256(Path(path).read_bytes()).hexdigest()
def _due(deadline):
    if monotonic()>=deadline:raise TimeoutError('interval cover allowance')
def _rational(value):
    if type(value)not in(int,str)and not isinstance(value,Fraction):raise ValueError('Exact rational endpoint required')
    return Fraction(value)
def _bounds(x):
    if not x.is_finite():raise ArithmeticError('Nonfinite interval')
    return [str(x.lower().fmpq()),str(x.upper().fmpq())]
def _ball(pair):
    a,b=map(_rational,pair)
    if a>b:raise ValueError('Reversed interval')
    return (arb(a.numerator)/a.denominator).union(arb(b.numerator)/b.denominator)
def _square(x):
    if isinstance(x,AF.Affine):return x.square()
    if not x.is_finite():raise ArithmeticError('Nonfinite interval square')
    return AF._square(x)

def _range(x):return x.range if isinstance(x,AF.Affine)else x

def _vec(rows):return tuple(map(_ball,rows))
def _pack(p):return [[v,[_bounds(x)for x in q]]for v,q in sorted(p.items())]


@dataclass(frozen=True)
class Prepared:
    document: str
    identity_json: str
    geometry: object

    def __post_init__(self):
        # Private invocation cache: the evaluator only reads these values.
        data=json.loads(self.document);identity=json.loads(self.identity_json)
        if identity['prepared_sha256']!=_digest(data):raise ValueError('Changed prepared data')
        object.__setattr__(self,'_data',data);object.__setattr__(self,'_identity',identity)
        object.__setattr__(self,'_proximity',PR.prepare(data))
        arrival={v:0 for v,_ in data['known']};h=data['hinge']
        for v in ([h['vertex']]if h['kind']=='circle'else data['faces'][h['face']]):arrival.setdefault(v,0)
        for stage,step in enumerate(data['steps'],1):
            for v in ([step['vertex']]if step['kind']in('sphere','contact')else data['faces'][step['face']]):arrival.setdefault(v,stage)
        object.__setattr__(self,'_near_faces',NF.prepare(data['faces'],arrival))

    @property
    def identity(self):return json.loads(self.identity_json)



def _metric_schedule(data):
    """Partition original metric pairs by first jointly known stage, no arithmetic."""
    arrival={v:0 for v,_ in data['known']};h=data['hinge']
    for v in ([h['vertex']]if h['kind']=='circle'else data['faces'][h['face']]):arrival.setdefault(v,0)
    for stage,step in enumerate(data['steps'],1):
        for v in ([step['vertex']]if step['kind']in('sphere','contact')else data['faces'][step['face']]):arrival.setdefault(v,stage)
    schedule=[[]for _ in range(len(data['steps'])+1)];unreached=[];pairs=[]
    for index,(pair,rows)in enumerate(data['radii']):
        if (len(pair)!=2 or any(type(v)is not int for v in pair)or pair[0]>=pair[1]or not rows):
            raise ValueError('Invalid original metric pair/radius bank')
        pairs.append(tuple(pair))
        if all(v in arrival for v in pair):schedule[max(arrival[v]for v in pair)].append(index)
        else:unreached.append(index)
    original={tuple(sorted(pair))for face in data['faces']for pair in combinations(face,2)}
    if len(pairs)!=len(set(pairs))or set(pairs)!=original:raise ValueError('Original metric pair partition changed')
    return schedule,unreached


def _validate_metric_schedule(data):
    expected,unreached=_metric_schedule(data)
    if data.get('metric_checks')!=expected or data.get('metric_unreached')!=unreached:
        raise ValueError('Changed first-known original metric schedule')


def target_gram_bound(U,V,R,rb,rc):
    """Outward triangle-area bound necessary for the new target itself.

    u=b-a,v=c-a,q=target-a; |q|^2=R. Their projections orthogonal to q
    give u.v in h*k/R +/- sqrt((U-h*h/R)*(V-k*k/R)). No variable
    coordinate is divided; inconclusive constant bounds return None.
    """
    if not R>0:return None
    h=(R+U-rb)/2;k=(R+V-rc)/2
    spread=_sqrt_nonnegative((U-_square(h)/R)*(V-_square(k)/R))
    center=h*k/R;dot=(center-spread).union(center+spread)
    bound=U*V-_square(dot)
    if not bound.is_finite()or not bound>0:return None
    return _bounds(bound)


def _target_dot_bound(U,V,R,rb,rc):
    """Constant target-projection bound; no known target coordinates needed."""
    if not R>0:return None
    h=(R+U-rb)/2;k=(R+V-rc)/2
    spread=_sqrt_nonnegative((U-_square(h)/R)*(V-_square(k)/R))
    center=h*k/R;dot=(center-spread).union(center+spread)
    return _bounds(dot)if dot.is_finite()else None


def _future_triple(G,p,record,req,distance_cache=None,proximity=None):
    """Reject only a proved impossible Gram determinant or projected dot.

    H is det Gram(b-a,c-a,target-a). It must be nonnegative even if
    the anchor Gram is zero. No variable division, square root, or rank
    assumption is used here. Every uncertainty keeps the original branch.
    """
    ids=record['anchors'];target=record['target']
    if distance_cache is None:distance_cache={}
    def distance(i,j):
        pair=tuple(sorted((i,j)))
        if pair in req:return req[pair][0]
        key=(i,j) # Preserve evaluation orientation and identical outward rounding.
        if key not in distance_cache:
            distance_cache[key]=sum((_square(x)for x in G.sub(p[i],p[j])),0)
        value=distance_cache[key]
        bound=proximity.distance2(i,j)if proximity is not None else None
        return _intersection(value,bound)if bound is not None else value
    if any(distance(i,j)is None for i,j in combinations(ids,2)):
        return dict(reason='persistent distance contradicts future anchors',anchors=ids)
    intersections={}
    for projection in record['projections']:
        a=projection['center'];b,c=projection['others']
        dot=(distance(a,b)+distance(a,c)-distance(b,c))/2
        if not dot.is_finite():continue
        lo,hi=map(Fraction,_bounds(dot));L,U=map(Fraction,projection['interval'])
        if max(lo,L)>min(hi,U):
            return dict(reason='future target projection contradiction',vertex=target,anchors=ids,
                        center=a,dot=_bounds(dot),necessary_dot=projection['interval'])
        intersections[a]=_intersection(dot,_ball([max(lo,L),min(hi,U)]))
    a,b,c=ids;uu=distance(a,b);ww=distance(a,c);dd=distance(b,c)
    uw=intersections[a] if a in intersections else (uu+ww-dd)/2
    ra,rb,rc=(req[tuple(sorted((target,j)))][0]for j in ids)
    h=(ra+uu-rb)/2;k=(ra+ww-rc)/2
    H=ra*(uu*ww-_square(uw))-(ww*_square(h)-2*uw*h*k+uu*_square(k))
    if H.is_finite()and H<0:
        return dict(reason='future three-sphere Gram determinant',vertex=target,anchors=ids,determinant=_bounds(H))
    return None


def auxiliary_sources():
    modules={'precompile_four_sphere.py':F,'precompile_affine.py':AF,'precompile_crossing.py':X,'precompile_secant.py':S,'precompile_panel_secants.py':PS,'precompile_height_slices.py':HS,
             'precompile_coincidence.py':CN,'precompile_kernel.py':K,'precompile_contact.py':PC,'precompile_contact_lowering.py':CL,
             'precompile_proximity.py':PR,'precompile_near_faces.py':NF,'precompile_height.py':HB,
             'precompile_relative_pieces.py':RP}
    for name,module in modules.items():
        if Path(module.__file__).resolve()!=Path(__file__).resolve().with_name(name):raise ValueError('Foreign interval auxiliary helper')
    return {name:_hash(module.__file__)for name,module in modules.items()}


def _selected(runtime):
    auxiliary_sources()
    if _hash(runtime.__file__)!=PINS['runtime.py']:raise ValueError('Changed selected interval runtime')
    modules={name:import_module('one_parameter.'+name)for name in('geometry','metric','planning')}
    for name,module in modules.items():
        if Path(module.__file__).resolve()!=(runtime.VENDOR/'one_parameter'/f'{name}.py').resolve():
            raise ValueError('Foreign loaded interval dependency '+name)
        if _hash(module.__file__)!=PINS[name+'.py']:raise ValueError('Changed interval source '+name)
    G=modules['geometry'];M=modules['metric']
    if G.metric is not M or M.A is not runtime.A:raise ValueError('Foreign exact scalar/metric module')
    return G,M,modules['planning']



def _reflection_directions(faces, steps, initial_known):
    """Necessary reflected-face relations, conditional on proper realization.

    A checked original sphere triple and its equal-radius old point force
    reflection. Three corresponding regular-panel corners extend that same
    reflection to the panel. No coordinates or original constraints change.
    """
    known = set(initial_known)
    groups = []
    for step in steps:
        if step['kind'] == 'sphere':
            step['reflection_directions'] = [
                dict(pair=list(pair), plane=list(plane))
                for plane, pairs in groups for pair in sorted(pairs)
                if pair[0] != pair[1] and set(pair) <= known]
            anchors = step['anchors']
            witness = next((r['witness'] for r in step['proper_witnesses']
                            if r['anchors'] == anchors), None)
            if witness is not None and step.get('noncollinearity'):
                pairs = {(a, a) for a in anchors}
                pairs.add(tuple(sorted((witness, step['vertex']))))
                groups.append((tuple(anchors), pairs))
            known.add(step['vertex'])
        elif step['kind'] == 'panel':
            target = faces[step['face']]
            for plane, pairs in groups:
                for source in faces:
                    if len(source) != len(target) or not set(source) <= known:
                        continue
                    n = len(source)
                    for sign in (-1, 1):
                        for shift in range(n):
                            mapping = [(source[i], target[(shift + sign*i) % n]) for i in range(n)]
                            # Any three distinct corners of a regular polygon
                            # are noncollinear; their affine extension is unique.
                            if sum(tuple(sorted(pair)) in pairs for pair in mapping) >= 3:
                                pairs.update(tuple(sorted(pair)) for pair in mapping)
            known.update(target)
        elif step['kind'] == 'contact':
            known.add(step['vertex'])


def prepare(faces,plan,seed,deadline,*,runtime,binding,precision=192,height_options=None):
    """Trusted exact seed and saved plan; no field, roots, or solver discovery.

    Invalid/unsupported/expired preparation raises: caller retains whole prefix.
    The exact seed's iteration order is retained for compiler witness matching.
    """
    _due(deadline)
    if type(precision)is not int or precision<64:raise ValueError('Precision >=64 required')
    G,M,P=_selected(runtime)
    faces=json.loads(_json(faces));plan=json.loads(_json(plan))
    if not faces or any(len(f)<3 or len(set(f))!=len(f)or any(type(v)is not int for v in f)for f in faces):
        raise ValueError('Normalized original face cycles required')
    vertices=set().union(*map(set,faces))
    if not seed or not set(seed)<=vertices or any(len(q)!=3 or any(type(x)is not runtime.A for x in q)for q in seed.values()):
        raise ValueError('Selected exact seed scalars required')
    h=plan['hinge'];kind=h.get('kind');a,b=h['edge']
    if kind not in('circle','hinge')or a==b or a not in seed or b not in seed:
        raise ValueError('Supported known circle axis required')
    if kind=='circle'and(h['vertex']in seed or h['vertex']not in vertices):raise ValueError('New circle vertex required')
    req=P.distances(faces)
    def radius(v,k):
        rows=req[tuple(sorted((v,k)))];n,d,_=rows[0]
        return M.chord(n,d)
    seed_text=[[v,[x.text()for x in q]]for v,q in seed.items()]
    with ctx.workprec(precision):
        enc=lambda q:[_bounds(G.enclosure(x))for x in q]
        known={v:enc(q)for v,q in seed.items()}
        panel_cache={};affine_cache={};exact_affine_cache={}
        def panel(n):
            if n not in panel_cache:
                _due(deadline);panel_cache[n]=M.panel(n)
            return panel_cache[n]
        auxiliary_panels=[]
        metric_keys={}
        for fi,f in enumerate(faces):
            for i,j in combinations(range(len(f)),2):
                k=min(j-i,len(f)-(j-i));key=[1,1] if k==1 else [len(f),k]
                metric_keys.setdefault(tuple(sorted((f[i],f[j]))),key)
            if len(f)<=3:continue
            local=dict(zip(f,panel(len(f))))
            for anchors in combinations(f,3):
                a0,b0,c0=anchors;ax,ay=local[a0]
                bx,by=M.sub(local[b0],(ax,ay));cx,cy=M.sub(local[c0],(ax,ay));den=bx*cy-by*cx
                if not den:raise ValueError('Singular regular panel anchors')
                affine=[[v,enc((((u-ax)*cy-(w-ay)*cx)/den,(bx*(w-ay)-by*(u-ax))/den))]for v,(u,w)in local.items()]
                auxiliary_panels.append(dict(face=fi,anchors=list(anchors),affine=affine))
        steps=[];known_labels=set(seed)
        known_labels.update([h['vertex']]if kind=='circle'else faces[h['face']])
        one,zero=runtime.A(1),runtime.A(0)
        piece_forms={v:{v:one}for v in known_labels}
        lowering=CL.lower(faces,plan,detect=PC.detect,orient=PC.orient,
                          initial_known=known_labels,check_deadline=lambda:_due(deadline))
        exact_pairs={}
        def prescribed(i,j):
            key=tuple(sorted((i,j)))
            if key not in exact_pairs:
                if key in req:exact_pairs[key]=radius(i,j)
                elif i in seed and j in seed:exact_pairs[key]=M.norm(M.sub(seed[i],seed[j]))
                else:exact_pairs[key]=None
            return exact_pairs[key]
        for original in lowering['numerical_steps']:
            _due(deadline);step=json.loads(_json(original));k=step['kind']
            if k=='panel':
                fi=step['face'];f=faces[fi];anchors=step['anchors']
                if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=set(f):raise ValueError('Three original panel anchors required')
                key=(fi,tuple(anchors))
                if key not in affine_cache:
                    local=dict(zip(f,panel(len(f))));x,y=local[anchors[0]]
                    bx,by=M.sub(local[anchors[1]],(x,y));cx,cy=M.sub(local[anchors[2]],(x,y));den=bx*cy-by*cx
                    if not den:raise ValueError('Singular regular panel anchors')
                    exact_affine_cache[key]=[[v,(((u-x)*cy-(w-y)*cx)/den,(bx*(w-y)-by*(u-x))/den)]for v,(u,w)in local.items()]
                    affine_cache[key]=[[v,enc(xy)]for v,xy in exact_affine_cache[key]]
                step['affine']=affine_cache[key]
                RP.panel(piece_forms,anchors,exact_affine_cache[key],one=one,zero=zero)
                known_labels.update(f)
            elif k=='contact':
                rule=PC.prepare(faces,step['center'],step['contact']['given_faces'],known_labels,
                                chord=M.chord,scalar_type=runtime.A,sign=lambda x:x.sign(),
                                sqrt=lambda x:x.sqrt(),check_deadline=lambda:_due(deadline))
                if rule is None or rule['witness']!=step['contact']:
                    raise ValueError('Contact preparation inconclusive; whole original domain retained')
                if step['vertex'] in known_labels or rule['witness']['rays'][3]!=step['vertex']:
                    raise ValueError('Contact target association changed')
                step['contact_constants']={name:_bounds(G.enclosure(rule[name]))for name in
                    ('numerator','denominator_lower','denominator_upper')}
                known_labels.add(step['vertex'])
                piece_forms.setdefault(step['vertex'],{step['vertex']:one})
            elif k=='sphere':
                v=step['vertex'];anchors=step['anchors']
                if v not in vertices or len(set(anchors))<3 or any(j==v or tuple(sorted((v,j)))not in req for j in anchors):
                    raise ValueError('Sphere needs three distinct prescribed-distance anchors')
                step['proper_witnesses']=[];step['target_gram_bounds']=[];step['sphere_pivots']=[]
                # Extra original constraints may provide a better necessary
                # target cover without changing the exact construction plan.
                available=sorted(j for j in known_labels if tuple(sorted((v,j)))in req)
                triples=list(combinations(anchors,3));seen={frozenset(ids)for ids in triples}
                for ids in combinations(available,3):
                    if frozenset(ids)not in seen:triples.append(ids);seen.add(frozenset(ids))
                for ordinal,ids in enumerate(triples):
                    _due(deadline)
                    pivots=[]
                    for center in ids:
                        b0,c0=[j for j in ids if j!=center]
                        U,V=prescribed(center,b0),prescribed(center,c0)
                        symmetric=(U is not None and V is not None and U==V
                                   and radius(v,b0)==radius(v,c0))
                        score=(not symmetric,-int(U is not None)-int(V is not None),ids.index(center))
                        pivots.append((score,dict(anchors=list(ids),ordered=[center,b0,c0],symmetric=symmetric)))
                    selected_pivot=min(pivots,key=lambda item:item[0])[1]
                    center,b0,c0=selected_pivot['ordered']
                    U,V=prescribed(center,b0),prescribed(center,c0)
                    selected_pivot['dot_bound']=None
                    if U is not None and V is not None:
                        selected_pivot['dot_bound']=_target_dot_bound(*(G.enclosure(z)for z in
                            (U,V,radius(v,center),radius(v,b0),radius(v,c0))))
                    step['sphere_pivots'].append(selected_pivot)
                    witness=next((k for k in sorted(known_labels)if k!=v and k not in ids and all(
                        prescribed(k,j)is not None and prescribed(k,j)==radius(v,j)for j in ids)),None)
                    if witness is not None:step['proper_witnesses'].append(dict(anchors=list(ids),witness=witness))
                    # Existence of the NEW target implies the projection bound;
                    # a pre-existing witness is needed only for root reflection.
                    bounds=[]
                    for center in ids:
                        other_b,other_c=[j for j in ids if j!=center];U,V=prescribed(center,other_b),prescribed(center,other_c)
                        if U is None or V is None:continue
                        args=[U,V,radius(v,center),radius(v,other_b),radius(v,other_c)]
                        bound=target_gram_bound(*(G.enclosure(x)for x in args))
                        if bound is not None:bounds.append(dict(center=center,others=[other_b,other_c],interval=bound,target=v))
                    best=max(bounds,key=lambda r:Fraction(r['interval'][0]))if bounds else None
                    if best is not None:step['target_gram_bounds'].append(dict(anchors=list(ids),gram_bound=best))
                    pivot_center,pivot_b,pivot_c=selected_pivot['ordered']
                    known_legs=sum(prescribed(pivot_center,j)is not None for j in(pivot_b,pivot_c))
                    selected_pivot['rank']=[best is None,not selected_pivot['symmetric'],-known_legs,ordinal]
                step['sphere_pivots'].sort(key=lambda record:record['rank'])
                known_labels.add(v)
                piece_forms.setdefault(v,{v:one})
            else:raise ValueError('Only checked finite panel/sphere/contact steps supported')
            steps.append(step)
        _reflection_directions(faces, steps, set(seed) | ({h['vertex']} if kind=='circle' else set(faces[h['face']])))
        transported_secants=PS.prepare(faces,h,seed,steps,M,check_deadline=lambda:_due(deadline))
        for record in transported_secants:
            steps[record['stage']].setdefault('transported_secants',[]).append(record)
        witness=None;collapsed_point=None
        if kind=='circle':
            ra,rb=radius(h['vertex'],a),radius(h['vertex'],b)
            witness=next((v for v in seed if M.norm(M.sub(seed[v],seed[a]))==ra and M.norm(M.sub(seed[v],seed[b]))==rb),None)
            if witness is not None:
                u=M.sub(seed[b],seed[a]);length=M.norm(u)
                if not length:raise ValueError('Coincident circle centers remain pending')
                origin=M.add(seed[a],M.scale(u,(ra-rb+length)/(2*length)))
                if not M.norm(M.sub(seed[witness],origin)):collapsed_point=seed[witness]
        if collapsed_point is not None:
            frame=dict(kind='witness',collapsed=True,witness=witness,collapsed_point=enc(collapsed_point))
        else:
            # This necessary prepass covers the geometric circle independently
            # of the symbolic compiler's parameter or any saved root row.
            _due(deadline);e,q,n,origin,radius_value=M.frame(faces,plan,seed)
            frame=dict(kind='orthonormal',e=enc(e),q=enc(q),n=enc(n),origin=enc(origin),radius=_bounds(G.enclosure(radius_value)))
            if kind=='circle':
                # Only exact fixed points on this very circle permit removal
                # of the distinct-label collision factor from a sphere normal.
                needed={r['source_point'] for r in transported_secants}
                for step in steps:
                    for pivot in step.get('sphere_pivots',[]):
                        legs=pivot['ordered'][1:]
                        if pivot['symmetric'] and h['vertex'] in legs:
                            needed.update(v for v in legs if v!=h['vertex'] and v in seed)
                frame['secants']=[]
                for fixed in sorted(needed):
                    rule=S.prepare(origin,q,n,radius_value,seed,circle_label=h['vertex'],point_label=fixed,
                                   scalar_type=runtime.A,sign=lambda x:x.sign(),check_deadline=lambda:_due(deadline))
                    if rule is None:continue
                    charts={}
                    for chart,co in rule['charts'].items():
                        charts[chart]=dict(constant=enc(M.add(M.scale(q,co['q'][0]),M.scale(n,co['n'][0]))),
                                          linear=enc(M.add(M.scale(q,co['q'][1]),M.scale(n,co['n'][1]))))
                    frame['secants'].append(dict(schema=S.SCHEMA,point_label=fixed,circle_label=h['vertex'],charts=charts,
                        homogeneous_parameter={k:x.text()for k,x in rule['homogeneous_parameter'].items()}))
            if kind=='hinge':
                f=faces[h['face']]
                if a not in f or f[(f.index(a)+1)%len(f)]!=b:raise ValueError('Directed original face edge required')
                ordered=f[f.index(a):]+f[:f.index(a)]
                frame['panel']=[[v,enc(xy)]for v,xy in zip(ordered,panel(len(f)))]
        _due(deadline)
        radii=[[sorted(pair),[_bounds(x)for x in rows]]for pair,rows in G.requirements(faces).items()]
        # A necessary metric constraint may become available well before the
        # selected constructive step. Test each newly known anchor set once;
        # already introduced coordinates are never overwritten by this interpreter.
        available=set(seed);available.update([h['vertex']]if kind=='circle'else faces[h['face']])
        seen3=set();seen4=set();future=[];known_stages=[]
        for stage in range(len(steps)+1):
            known_stages.append(sorted(available))
            triples=[];quads=[]
            for target in sorted(vertices-available):
                _due(deadline)
                neighbours=[j for j in sorted(available)if tuple(sorted((target,j)))in req]
                for ids in combinations(neighbours,3):
                    key=(target,ids)
                    if key in seen3:continue
                    seen3.add(key);projections=[]
                    for center in ids:
                        x,y=[j for j in ids if j!=center];U,V=prescribed(center,x),prescribed(center,y)
                        if U is None or V is None:continue
                        args=[U,V,radius(target,center),radius(target,x),radius(target,y)]
                        dot=_target_dot_bound(*(G.enclosure(z)for z in args))
                        if dot is not None:projections.append(dict(center=center,others=[x,y],interval=dot))
                    triples.append(dict(target=target,anchors=list(ids),projections=projections))
            for record in F.select(available,vertices,prescribed,positive=lambda value:value.sign()>0):
                _due(deadline);key=(record['target'],tuple(sorted(record['anchors'])))
                if key in seen4:continue
                seen4.add(key);quads.append(dict(record,L=_bounds(G.enclosure(record['L'])),R=_bounds(G.enclosure(record['R']))))
            future.append(dict(triples=triples,quadruples=quads))
            if stage<len(steps):
                step=steps[stage]
                available.update([step['vertex']]if step['kind']in('sphere','contact')else faces[step['face']])
        data=dict(faces=faces,plan=plan,seed=seed_text,known=[[v,q]for v,q in known.items()],hinge=h,frame=frame,auxiliary_panels=auxiliary_panels,metric_keys=[[list(k),v]for k,v in sorted(metric_keys.items())],steps=steps,radii=radii,future=future,
                  crossings=X.prepare(faces,known_stages),numerical_lowering=lowering)
        data['height_relaxation']=HS.checked_options(height_options)
        data['relative_pieces']=RP.prepare(piece_forms,zero=zero,
            enclose=lambda x:_bounds(G.enclosure(x)),check_deadline=lambda:_due(deadline))
        data['metric_checks'],data['metric_unreached']=_metric_schedule(data)
        data['kernel_faces']=K.orient(faces)
        data['coincidence_normals']=(CN.prepare(faces,plan,seed,steps,M.frame(faces,plan,seed),M,radius,enc,lambda x:_bounds(G.enclosure(x)),deadline)
                                      if kind=='circle' and frame['kind']=='orthonormal' else [])
    _due(deadline)
    identity=dict(schema=SCHEMA,source_sha256=_hash(__file__),selected_sources=PINS,
                  auxiliary_sources=auxiliary_sources(),runtime=runtime.identity(),
                  arb_extension_sha256=_hash(sys.modules[arb.__module__].__file__),precision=precision,
                  caller=binding,prepared_sha256=_digest(data),faces_sha256=_digest(faces),plan_sha256=_digest(plan),seed_sha256=_digest(seed_text))
    _due(deadline)
    return Prepared(_json(data),_json(identity),G)


def _sqrt_nonnegative(value):
    if isinstance(value,AF.Affine):return value.sqrt_nonnegative()
    lo,hi=map(Fraction,_bounds(value));lo=max(lo,Fraction(0));hi=max(hi,Fraction(0))
    a=arb(0)if not lo else(arb(lo.numerator)/lo.denominator).sqrt()
    b=arb(0)if not hi else(arb(hi.numerator)/hi.denominator).sqrt()
    return a.union(b)


def _intersection(x,y):
    if not x.is_finite()or not y.is_finite():raise ArithmeticError('Nonfinite interval intersection')
    if isinstance(x,AF.Affine):return x.restrict_range(_range(y))
    try:return x.intersection(_range(y))
    except ValueError:return None


def _norm_clip(vector,squared_length):
    """Each component obeys |v_i| <= sqrt(|v|^2) on the metric locus."""
    if not squared_length.is_finite():return vector
    if squared_length<0:return None
    radius=_sqrt_nonnegative(_range(squared_length)).abs_upper()
    bound=arb(0,radius);result=[]
    for value in vector:
        clipped=_intersection(value,bound)
        if clipped is None:return None
        result.append(clipped)
    return tuple(result)


def _sphere_box_cover(children,anchors,radii,why):
    """Necessary anchor-radius boxes; retain original sign-slot identities."""
    boxes=[]
    for anchor,radius2 in zip(anchors,radii):
        if not radius2.is_finite():raise ArithmeticError('Nonfinite original radius')
        if radius2<0:return [],dict(why,reason='negative original squared radius')
        offset=arb(0,_sqrt_nonnegative(_range(radius2)).abs_upper())
        boxes.append(tuple(value+offset for value in anchor))
    kept=[];slots=[];excluded=[]
    for sign,point in enumerate(children):
        point=list(point);bad=None
        for ai,box in enumerate(boxes):
            for axis,bound in enumerate(box):
                value=_intersection(point[axis],bound)
                if value is None:bad=dict(sign=sign,anchor_index=ai,axis=axis);break
                point[axis]=value
            if bad is not None:break
        if bad is None:kept.append(tuple(point));slots.append(sign)
        else:excluded.append(bad)
    return kept,dict(why,raw_sign_count=len(children),retained_sign_slots=slots,
                     excluded_sign_slots=excluded,anchor_radius_boxes=True)


def _auxiliary_completion(G,p,blocked,data,req,scalar,deadline,proximity=None):
    """A necessary finite extension using other available original constraints.

    Every child retains all proper realizations in its corresponding root sign;
    a missing usable pivot is inconclusive. Original planned operations and all
    metric obligations remain and will be checked when their stage is reached.
    """
    for record in data['auxiliary_panels']:
        _due(deadline)
        if not set(record['anchors'])<=p.keys() or all(v in p for v,xy in record['affine']):continue
        a,b,c=(p[j]for j in record['anchors']);new=dict(p)
        for v,xy in record['affine']:
            x,y=map(scalar,xy);q=G.add(a,G.add(G.mul(x,G.sub(b,a)),G.mul(y,G.sub(c,a))))
            if v in p and any(not(u-w).contains(0)for u,w in zip(p[v],q)):
                return [],dict(kind='auxiliary_panel',face=record['face'],reason='original panel disagreement')
            if v not in new:new[v]=q
        return [new],dict(kind='auxiliary_panel',face=record['face'],anchors=record['anchors'])
    keys={tuple(pair):tuple(key)for pair,key in data['metric_keys']}
    key=lambda i,j:keys.get(tuple(sorted((i,j))))
    vertices=sorted(set().union(*map(set,data['faces']))-p.keys())
    candidates=[]
    for v in vertices:
        available=sorted(j for j in p if tuple(sorted((v,j)))in req)
        for ids in combinations(available,3):
            witness=next((j for j in sorted(p)if j not in ids and all(key(j,a) is not None and key(j,a)==key(v,a)for a in ids)),None)
            candidates.append(((v!=blocked,witness is None,v,ids),v,ids,witness))
    for score,v,ids,witness in sorted(candidates):
        _due(deadline)
        pivots=[]
        for a in ids:
            b,c=[j for j in ids if j!=a]
            symmetric=key(a,b)is not None and key(a,b)==key(a,c) and key(v,b)==key(v,c)
            pivots.append(((not symmetric,-sum(key(a,j)is not None for j in(b,c)),a),[a,b,c],symmetric))
        _,ordered,symmetric=min(pivots)
        noncollinear=(len({key(v,j)for j in ids})==1 or any(set(ids)<=set(f)for f in data['faces']))
        radii=[req[tuple(sorted((v,j)))][0]for j in ordered]
        children,why=_sphere(G,p,ordered,radii,req,witness,symmetric=symmetric,proper_noncollinear=noncollinear,proximity=proximity)
        if children is None or any(not x.is_finite()for q in children for x in q):continue
        return [p|{v:q}for q in children],dict(kind='auxiliary_sphere',vertex=v,anchors=ordered,primitive=why)
    return None,None


def _contract_complete(G,points,data,req,deadline,proximity=None):
    """Bounded reverse propagation of original face and sphere constraints.

    Every update intersects a current box with another necessary enclosure.
    Sphere roots are BOTH retained; uncertain Gram leaves that update unused.
    Neither iteration limits nor width priorities are exclusion predicates.
    """
    p=dict(points);keys={tuple(pair):tuple(key)for pair,key in data['metric_keys']}
    key=lambda a,b:keys.get(tuple(sorted((a,b))))
    def width(v):return max(float(x.rad())for x in p[v])
    for iteration in range(2):
        for record in data['auxiliary_panels']:
            _due(deadline)
            a,b,c=(p[v]for v in record['anchors'])
            for v,xy in record['affine']:
                x,y=map(_ball,xy)
                q=G.add(a,G.add(G.mul(x,G.sub(b,a)),G.mul(y,G.sub(c,a))))
                new=tuple(_intersection(x,y)for x,y in zip(p[v],q))
                if any(x is None for x in new):return None,dict(reason='reverse original panel contradiction',face=record['face'],vertex=v)
                p[v]=new
        for v in sorted(p,key=lambda v:-width(v)):
            # A cost gate, not a claim that these coordinates are exact.
            if width(v)<1e-10:continue
            available=[a for a in p if tuple(sorted((v,a)))in req]
            triples=sorted(combinations(available,3),key=lambda ids:sum(width(a)for a in ids))
            for triple in triples[:8]:
                _due(deadline);pivots=[]
                for a in triple:
                    b,c=[x for x in triple if x!=a]
                    symmetric=key(a,b)is not None and key(a,b)==key(a,c)and key(v,b)==key(v,c)
                    pivots.append(((not symmetric,-sum(key(a,x)is not None for x in(b,c)),a),[a,b,c],symmetric))
                _,ids,sym=min(pivots);radii=[req[tuple(sorted((v,a)))][0]for a in ids]
                children,why=_sphere(G,p,ids,radii,req,symmetric=sym,proximity=proximity)
                if children is None:continue
                children=[q for q in children if all((x-y).contains(0)for x,y in zip(q,p[v]))]
                if not children:return None,dict(reason='reverse original sphere contradiction',vertex=v,anchors=ids,primitive=why)
                hull=list(children[0])
                for q in children[1:]:hull=[x.union(y)for x,y in zip(hull,q)]
                new=tuple(_intersection(x,y)for x,y in zip(p[v],hull))
                if any(x is None for x in new):return None,dict(reason='reverse original sphere boxes disjoint',vertex=v,anchors=ids)
                p[v]=new
    for (a,b),radii in req.items():
        _due(deadline);d=sum((_square(x-y)for x,y in zip(p[a],p[b])),arb(0))
        if any(not(d-r).contains(0)for r in radii):return None,dict(reason='contracted original chord contradiction',pair=[a,b])
    return p,None


def _sphere_locus_box(p,target,req,space,proximity=None):
    """Superset of every target satisfying its known anchor radii, any rank.

    This is an absence-only enclosure, never a finite root or existence claim.
    No Gram inverse or noncollinearity premise is needed.
    """
    anchors=sorted(j for j in p if tuple(sorted((target,j))) in req or
                   (proximity is not None and proximity.distance2(target,j)is not None))
    point=None
    for j in anchors:
        pair=tuple(sorted((target,j)))
        radius=req[pair][0]if pair in req else proximity.distance2(target,j)
        if radius<0:return [],dict(reason='negative original squared radius')
        offset=arb(0,_sqrt_nonnegative(_range(radius)).abs_upper())
        box=tuple(space.constant(_range(x)+offset) for x in p[j])
        if point is None:point=box
        else:
            point=tuple(_intersection(x,y) for x,y in zip(point,box))
            if any(x is None for x in point):
                return [],dict(reason='original sphere radius boxes disjoint',anchors=anchors)
    if point is None:raise ValueError('Sphere enclosure requires an original anchor')
    return [point],dict(reason='all-rank sphere locus box',anchors=anchors,
                       finite_roots_claimed=False,existence_claimed=False)


def _height_slice_children(G,foot,unit_normal,whole_height,heights,record):
    """Intersect each new coordinate enclosure with its original sign cover."""
    full_offset=G.mul(whole_height,unit_normal)
    previous=[G.sub(foot,full_offset),G.add(foot,full_offset)]
    children=[];mapping=[]
    for ordinal,height in enumerate(heights):
        offset=G.mul(height,unit_normal)
        for sign,point in enumerate([G.sub(foot,offset),G.add(foot,offset)]):
            narrow=tuple(_intersection(x,y) for x,y in zip(point,previous[sign]))
            if any(x is None for x in narrow):
                continue
            children.append(narrow);mapping.append(dict(interval=ordinal,sign=sign))
    return children,dict(record,child_mapping=mapping,coordinate_intersection=True)


def _sphere(G,p,ids,radii,req,witness=None,gram_bound=None,*,symmetric=False,dot_bound=None,secant=None,proper_noncollinear=False,normal_cover=None,proximity=None,target=None,height_options=None):
    """Necessary locus: known original center chords replace repeated squares."""
    a,b,c=(p[j]for j in ids);u=G.sub(b,a);w=G.sub(c,a)
    sources=[]
    def distance(i,j):
        pair=tuple(sorted((i,j)))
        if pair in req:sources.append(dict(pair=list(pair),source='original prescribed chord'));return req[pair][0]
        value=sum((_square(x) for x in G.sub(p[i],p[j])),0)
        bound=proximity.distance2(i,j)if proximity is not None else None
        sources.append(dict(pair=list(pair),source='persistent distance'if bound is not None else'coordinate squared norm'))
        return _intersection(value,bound)if bound is not None else value
    uu,ww,dd=distance(ids[0],ids[1]),distance(ids[0],ids[2]),distance(ids[1],ids[2])
    if any(x is None for x in(uu,ww,dd)):
        return [],dict(reason='persistent center distances disjoint')
    u=_norm_clip(u,uu);w=_norm_clip(w,ww)
    if u is None or w is None:return [],dict(reason='original center length coordinate bounds disjoint')
    normal=G.cross(u,w)
    # Three expressions for the same scalar product. Keep the affine form
    # of the direct dot product while enforcing the other necessary ranges.
    uw=G.dot(u,w)
    for other in ((uu+ww-dd)/2,
                  (sum((_square(x)for x in G.add(u,w)),0)-uu-ww)/2):
        uw=_intersection(uw,other)
        if uw is None:return [],dict(reason='equivalent original center dot bounds disjoint')
    if dot_bound is not None:
        uw=_intersection(uw,_ball(dot_bound))
        if uw is None:return [],dict(reason='original target projection dot bounds disjoint')
    gram=uu*ww-_square(uw)
    gram=_intersection(gram,sum((_square(x)for x in normal),0))
    if gram is None:return [],dict(reason='equivalent original Gram bounds disjoint')
    if gram_bound is not None:
        a0,a1=map(Fraction,_bounds(gram));b0,b1=map(Fraction,gram_bound['interval'])
        if max(a0,b0)>min(a1,b1):return [],dict(reason='original target projection Gram bounds disjoint',gram_bound=gram_bound)
        gram=_intersection(gram,_ball([max(a0,b0),min(a1,b1)]))
    ra,rb,rc=radii;h=(ra+uu-rb)/2;k=(ra+ww-rc)/2
    H=ra*gram-(ww*_square(h)-2*uw*h*k+uu*_square(k))
    # Same determinant, centered on the prescribed target projection. This
    # divides only by positive original radius, never by a variable Gram.
    if ra>0:
        centered=ra*((uu-_square(h)/ra)*(ww-_square(k)/ra)-_square(uw-h*k/ra))
        H=_intersection(H,centered)
        if H is None:return [],dict(reason='equivalent sphere height determinant bounds disjoint')
    why=dict(gram=str(gram),height_numerator=str(H),center_metric_sources=sources,target_gram_bound=gram_bound,symmetric=symmetric)
    if H<0:return [],dict(why,reason='negative original sphere Gram determinant')
    if target is not None:
        existing=proximity.height_fact((target,*ids)) if proximity is not None else None
        # Any affine combination of the anchors lies in their plane. Its
        # squared residual is at least the perpendicular height H/Gram.
        # This cheap strict test skips only creation of a new small fact;
        # existing persistent constraints still receive every tightening.
        too_high=existing is None and gram>0 and H>gram/100
        fact=None if too_high else HB.sphere_fact(target,ids,radii,uu,uw,ww,gram,symmetric=symmetric,existing=existing)
        if fact is not None:
            why['height_bound']=fact
            if fact.get('excluded'):
                return [],dict(why,reason='negative squared affine residual from original sphere distances')
    normal=_norm_clip(normal,gram)
    if normal is None:return [],dict(why,reason='original normal norm coordinate bounds disjoint')
    # A known proper witness fixes the reflected root without a unit normal.
    # The original plan certificate supplies pointwise noncollinearity even
    # when the closed interval includes an improper coincident-anchor limit.
    if symmetric and witness is not None and proper_noncollinear:
        denominator=uu+uw
        if denominator>0:
            foot=G.add(a,G.mul(h/denominator,G.add(u,w)))
            point=G.sub(G.mul(2,foot),p[witness])
            return _sphere_box_cover([point],(a,b,c),radii,
                dict(why,reason='certified proper reflected root without normal division',witness=witness))
    cancelled_normal=normal_cover if symmetric else None
    if cancelled_normal is not None:why['normal_rule']='exact coincidence and interval derivative'
    if symmetric and secant is not None:
        if set(ids[1:])!={secant['fixed'],secant['moving']} or secant['fixed']==secant['moving']:
            raise ValueError('Certified direction does not match the symmetric sphere legs')
        candidate=G.cross(G.sub(p[secant['fixed']],a),secant['direction'])
        norm2=sum((_square(x)for x in candidate),0)
        if norm2>0:
            # This vector is only proportional to the original cross product.
            # Use its OWN norm; both signs absorb the removed factor's sign.
            cancelled_normal=_norm_clip(G.mul(1/_sqrt_nonnegative(norm2),candidate),arb(1))
            if cancelled_normal is None:return [],dict(why,reason='cancelled unit normal bounds disjoint')
            why.update(normal_rule=secant.get('rule', 'checked circle secant'),collision_labels=[secant['fixed'],secant['moving']])
    near=next((pair for pair in combinations(ids,2)if proximity is not None
               and tuple(sorted(pair))in proximity.near_pairs),None)
    # Proximity adds necessary bounds; it must not discard an available
    # finite construction. Only an unproved-positive Gram needs deferral.
    if near is not None and cancelled_normal is None and not gram>0:
        return None,dict(why,reason='persistent near anchors; normalization deferred',
                         near_anchor_deferred=True,pair=list(near),bound=proximity.bound_proof(*near))
    if not gram>0 and cancelled_normal is None:return None,dict(why,reason='uncertain original sphere Gram')
    if symmetric:
        # EXACT preparation established U=V and rb=rc. Cancelling the common
        # factor avoids the artificial (L-S)/(L^2-S^2) interval division.
        denominator=uu+uw
        if not denominator>0:return None,dict(why,reason='uncertain symmetric sphere denominator')
        foot=G.add(a,G.mul(h/denominator,G.add(u,w)))
        if witness is not None:
            point=G.sub(G.mul(2,foot),p[witness])
            return _sphere_box_cover([point],(a,b,c),radii,dict(why,reason='properness forces reflected sphere root',witness=witness))
        height2=ra-2*_square(h)/denominator
        if height2<0:return [],dict(why,reason='negative symmetric sphere height')
        unit_normal=(cancelled_normal if cancelled_normal is not None else
                     _norm_clip(G.mul(1/_sqrt_nonnegative(gram),normal),arb(1)))
        if unit_normal is None:return [],dict(why,reason='unit sphere normal bounds disjoint')
        whole_height=_sqrt_nonnegative(height2)
        lifted=HS.slices(height2,height_options,root_value=whole_height,range_of=_range,bounds=_bounds,ball=_ball)
        if lifted is not None:
            heights,record=lifted
            children,record=_height_slice_children(G,foot,unit_normal,whole_height,heights,record)
            return _sphere_box_cover(children,(a,b,c),radii,dict(why,reason='all independent small-height slices and both signs',height_relaxation=record))
        offset=G.mul(whole_height,unit_normal)
        return _sphere_box_cover([G.sub(foot,offset),G.add(foot,offset)],(a,b,c),radii,
                                 dict(why,reason='both symmetric sphere signs including tangency'))
    if witness is not None:
        point=G.sub(p[witness],G.mul(2*G.dot(normal,G.sub(p[witness],a))/gram,normal))
        return _sphere_box_cover([point],(a,b,c),radii,dict(why,reason='properness forces reflected sphere root',witness=witness))
    foot=G.add(a,G.mul(1/gram,G.add(G.mul(ww*h-uw*k,u),G.mul(uu*k-uw*h,w))))
    whole_height=_sqrt_nonnegative(H/gram) if height_options is not None else None
    lifted=HS.slices(H/gram,height_options,root_value=whole_height,range_of=_range,bounds=_bounds,ball=_ball) if height_options is not None else None
    if lifted is not None:
        unit_normal=_norm_clip(G.mul(1/_sqrt_nonnegative(gram),normal),arb(1))
        if unit_normal is None:return [],dict(why,reason='unit sphere normal bounds disjoint')
        heights,record=lifted
        children,record=_height_slice_children(G,foot,unit_normal,whole_height,heights,record)
        return _sphere_box_cover(children,(a,b,c),radii,dict(why,reason='all independent small-height slices and both signs',height_relaxation=record))
    off=G.mul(_sqrt_nonnegative(H)/gram,normal)
    return _sphere_box_cover([G.sub(foot,off),G.add(foot,off)],(a,b,c),radii,dict(why,reason='both sphere signs including tangency'))


def _blocked_original_metric_check(G,p,stage,data,req,deadline,proximity):
    """Try one ready later original sphere before retaining a blocked branch.

    This is absence-only lookahead. No constructed point or changed bounds are
    retained. An inconclusive pivot/sign leaves the original pending branch.
    """
    candidates=[]
    for future in data['steps'][stage+1:]:
        if future['kind']!='sphere' or future.get('original_operation') is None:
            continue
        v=future['vertex'];anchors=set(future['anchors'])
        if v in p or not anchors<=p.keys():continue
        pairs=[tuple(sorted((v,a))) for a in sorted(p.keys()-anchors)
               if tuple(sorted((v,a))) in req]
        if pairs:candidates.append((-len(pairs),future['original_operation'],future,pairs))
    if not candidates:return None
    _,_,step,pairs=min(candidates,key=lambda row:row[:2]);v=step['vertex']
    # Cost only: the optional construction is rarely useful while its known
    # points occupy broad boxes. Require each coordinate diameter to be at
    # most one eighth of the shortest original target radius. This compares
    # established geometric bounds, not parameter widths or census labels.
    # Skipping makes no exclusion and retains the original pending branch.
    labels=set(step['anchors'])|{a for pair in pairs for a in pair if a!=v}
    radius2=min(_range(req[tuple(sorted((v,a)))][0]).lower() for a in labels)
    if not radius2>0:return None
    largest=arb(0)
    for a in labels:
        for x in p[a]:
            uncertainty=_range(x).rad()
            if not 256*uncertainty*uncertainty<=radius2:return None
            if uncertainty>largest:largest=uncertainty
    record=dict(vertex=v,original_operation=step['original_operation'],
                cost_gate=dict(rule='known coordinate diameter at most one eighth of shortest original radius',
                               largest_coordinate_radius=str(largest),minimum_squared_radius=str(radius2)),
                original_metric_pairs=[list(pair)for pair in pairs],excluded=False,
                reason='no finite lookahead pivot')
    for pivot in step['sphere_pivots']:
        _due(deadline)
        ids=pivot['anchors'];ordered=pivot['ordered']
        if not set(ids)<=p.keys():continue
        bound=next((r['gram_bound']for r in step['target_gram_bounds']if r['anchors']==list(ids)),None)
        radii=[req[tuple(sorted((v,a)))][0]for a in ordered]
        # Both sphere signs remain. Omitting a prepared properness witness,
        # secant simplification and height split can only weaken this test.
        children,why=_sphere(G,p,ordered,radii,req,None,bound,
            symmetric=pivot['symmetric'],dot_bound=pivot['dot_bound'],
            proximity=proximity)
        if children is None:continue
        record.update(anchors=list(ordered),primitive=why,children=len(children),
                      reason='a lookahead child remains possible')
        contradictions=[]
        for index,point in enumerate(children):
            _due(deadline)
            if any(not x.is_finite()for x in point):return record
            bad=None
            for pair in pairs:
                other=pair[0]if pair[1]==v else pair[1]
                distance=sum((_square(x)for x in G.sub(point,p[other])),0)
                for ri,radius in enumerate(req[pair]):
                    residual=distance-radius
                    if not residual.contains(0):
                        bad=dict(child=index,pair=list(pair),radius_index=ri,residual=_bounds(residual));break
                if bad:break
            if bad is None:return record
            contradictions.append(bad)
        record.update(excluded=True,reason='every ready original sphere child contradicts an original metric',
                      contradictions=contradictions)
        return record
    return record


def validate_prepared(prepared,expected_identity=None):
    """Validate once at trusted invocation entry/end, or per external cell call."""
    identity=prepared._identity;data=prepared._data;G=prepared.geometry
    _validate_metric_schedule(data)
    if identity['source_sha256']!=_hash(__file__)or identity['prepared_sha256']!=_digest(data):raise ValueError('Changed prepared source/data')
    if identity['auxiliary_sources']!=auxiliary_sources():raise ValueError('Changed interval auxiliary source')
    if expected_identity is not None and identity!=expected_identity:raise ValueError('Changed caller/prepared binding')
    if G is not sys.modules.get('one_parameter.geometry')or _hash(G.__file__)!=PINS['geometry.py']:raise ValueError('Changed loaded interval primitive')


def evaluate_cell(prepared,chart,endpoints,deadline,*,max_nodes=128,expected_identity=None):
    """Checked external API; trusted runner uses the same private evaluator."""
    began=monotonic();validate_prepared(prepared,expected_identity)
    answer=_evaluate_cell(prepared,chart,endpoints,deadline,max_nodes=max_nodes)
    answer['binding']=prepared.identity;answer['seconds']=monotonic()-began;return answer


def _evaluate_cell(prepared,chart,endpoints,deadline,*,max_nodes=128):
    # A narrow cell already receives this allowance in the retry policy.
    # Give it once to the live search instead of repeating the same prefix.
    lo,hi=map(_rational,endpoints)
    allowance=4*max_nodes if hi-lo<=Fraction(1,16777216) else max_nodes
    return _evaluate_cell_limited(prepared,chart,endpoints,deadline,max_nodes=allowance)


def _evaluate_cell_limited(prepared,chart,endpoints,deadline,*,max_nodes=128):
    began=monotonic()
    first=_evaluate_cell_once(prepared,chart,endpoints,deadline,max_nodes=max_nodes)
    lo,hi=map(_rational,endpoints)
    if (first['status']!='pending' or hi-lo>Fraction(1,65536)
            or monotonic()>=deadline or not any(t.get('primitive',{}).get('reason')=='all-rank sphere locus box'for t in first['trace'])):
        return first
    second=_evaluate_cell_once(prepared,chart,endpoints,deadline,max_nodes=max_nodes,auxiliary=True)
    second['trace'].insert(0,dict(kind='coarse_locus_attempt',status=first['status'],reason=first['reason'],nodes=first['nodes']))
    second['nodes']+=first['nodes'];second['shared_root_allocations']+=first.get('shared_root_allocations',0);second['seconds']=monotonic()-began
    return second


def _evaluate_cell_once(prepared,chart,endpoints,deadline,*,max_nodes=128,auxiliary=False):
    """Requires invocation-validated immutable Prepared; no repeated parsing."""
    began=monotonic();identity=prepared._identity;data=prepared._data;G=prepared.geometry
    if chart not in('direct','reciprocal')or len(endpoints)!=2:raise ValueError('Two bounded projective charts required')
    lo,hi=map(_rational,endpoints)
    if not -1<=lo<=hi<=1:raise ValueError('Cell must lie in [-1,1]')
    if type(max_nodes)is not int or max_nodes<1:raise ValueError('Positive node allowance required')
    trace=[];nodes=0;survivors=[];future_checks=0;metric_pair_checks=0;metric_radius_checks=0
    proximity_stats={};proximity_facts=[];space=None;pieces=None
    def result(status,reason):
        return dict(schema=SCHEMA,chart=chart,input_cell=[str(lo),str(hi)],status=status,excluded=status=='excluded',
                    whole_cell_pending=status=='pending',reason=reason,nodes=nodes,trace=trace,survivors=survivors,future_checks=future_checks,
                    metric_pair_checks=metric_pair_checks,metric_radius_checks=metric_radius_checks,
                    proximity=dict(epsilon='1/100',statistics=proximity_stats,facts=proximity_facts),
                    shared_root_allocations=space.shared_root_count if space is not None else 0,
                    relative_piece_statistics=dict(pieces.statistics)if pieces is not None else {},
                    seconds=monotonic()-began,existence_proved=False,finite_image_proved=False,body_complete=False)
    try:
        with ctx.workprec(identity['precision']):
            space=AF.Space(1)
            scalar=lambda pair:space.constant(_ball(pair))
            vector=lambda rows:tuple(scalar(pair)for pair in rows)
            pieces=RP.Geometry(G,data['relative_pieces'],scalar=scalar,intersection=_intersection,range_of=_range)
            G=pieces
            _due(deadline);t=space.parameter(_ball((lo,hi)));p={v:vector(q)for v,q in data['known']};h=data['hinge'];f=data['frame']
            if f['kind']=='witness':
                if f['collapsed']:point=vector(f['collapsed_point'])
                else:
                    w,radial,tangent,weights,scales=map(lambda k:vector(f[k]),('w','radial','tangent','weights','scales'))
                    d=G.add(tangent,G.mul(t,radial))if chart=='direct'else G.add(G.mul(t,tangent),radial)
                    wd=lambda a,b:sum((x*y*z for x,y,z in zip(a,b,weights)),0)
                    den=wd(d,d)
                    if not den>0:return result('pending','uncertain original circle denominator')
                    q=G.sub(w,G.mul(2*wd(radial,d)/den,d));point=tuple(x*y for x,y in zip(q,scales))
                p[h['vertex']]=point
            else:
                # Retain the same epsilon in both circle coordinates.
                tt=_square(t);den=1+tt;co=(1-tt)/den if chart=='direct'else(tt-1)/den;si=2*t/den
                trans=G.add(G.mul(co,vector(f['q'])),G.mul(si,vector(f['n'])))
                if h['kind']=='circle':p[h['vertex']]=G.add(vector(f['origin']),G.mul(scalar(f['radius']),trans))
                else:
                    for v,xy in f['panel']:
                        x,y=map(scalar,xy);point=G.add(p[h['edge'][0]],G.add(G.mul(x,vector(f['e'])),G.mul(y,trans)))
                        if v in p and any(not(a-b).contains(0)for a,b in zip(p[v],point)):
                            trace.append(dict(word=[],reason='hinge disagrees with known original corner',vertex=v));return result('excluded','original hinge contradiction')
                        if v not in p:p[v]=point
            secants={record['point_label']:G.add(vector(record['charts'][chart]['constant']),
                       G.mul(t,vector(record['charts'][chart]['linear'])))for record in f.get('secants',[])}
            metric_rows=[(tuple(pair),list(map(scalar,rows)))for pair,rows in data['radii']]
            req=dict(metric_rows);stack=[(0,p,[],None,False)];steps=data['steps']
            while stack:
                _due(deadline)
                capped=nodes>=max_nodes
                # A finite child inherits the necessary residual but its new
                # coordinates have not yet reached the propagation queue.
                # Drain that information even at the construction allowance.
                if capped and not (stack[-1][3] is not None and stack[-1][3].height_facts):
                    return result('pending','node allowance; whole cell retained')
                stage,p,word,proximity,force_height=stack.pop();nodes+=1;bad=None
                previous_proximity=proximity;input_points=p
                pieces.set_points({})
                p,proximity,bad,statistics=PR.advance(p,proximity,prepared._proximity,req,G,space,deadline,activate_height=force_height or capped)
                pieces.set_points(p or {})
                for key,value in statistics.items():
                    if isinstance(value,(int,float)):proximity_stats[key]=proximity_stats.get(key,0)+value
                if proximity is not None and proximity.active:
                    if statistics.get('bound_changes',0) or statistics.get('new_near_pairs',0):
                        proximity_facts.append(dict(stage=stage,word=word,**proximity.summary()))
                if bad:
                    if proximity is not None and proximity.active:bad['propagation']=proximity.summary(include_facts=True,include_proofs=True)
                    trace.append(dict(word=word,stage=stage,**bad));continue
                revisit=proximity is not None and proximity.active
                changed_points=({v for v in p if previous_proximity is None or not previous_proximity.active
                    or previous_proximity.observed.get(v)is not input_points[v]
                    or v not in previous_proximity.boxes or v not in proximity.boxes
                    or previous_proximity.boxes[v].box!=proximity.boxes[v].box}if revisit else set())
                changed_distances=set()
                if revisit and previous_proximity is not None and previous_proximity.active:
                    for pair,bound in proximity.distances.items():
                        if pair in req:continue
                        previous=previous_proximity.distances.get(pair)
                        if previous is None or (bound.lower,bound.upper)!=(previous.lower,previous.upper):
                            changed_distances.add(pair)
                metric_indices=(range(len(metric_rows))if revisit else data['metric_checks'][stage])
                for index in metric_indices:
                    (a,b),radii=metric_rows[index]
                    if revisit and (a not in p or b not in p):continue
                    if revisit and not ({a,b}&changed_points):continue
                    if a not in p or b not in p:raise ValueError('Scheduled original metric endpoints unavailable')
                    metric_pair_checks+=1
                    d=sum((_square(x)for x in G.sub(p[a],p[b])),0)
                    for ri,r in enumerate(radii):
                        metric_radius_checks+=1
                        if not(d-r).contains(0):bad=dict(reason='original prescribed chord',pair=[a,b],radius_index=ri,residual=_bounds(d-r));break
                    if bad:break
                if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                # Coordinates are immutable during this node. Never reuse across branches.
                distance_cache={}
                future_records=data['future']if revisit else[data['future'][stage]]
                for record in (r for block in future_records for r in block['triples']):
                    if revisit and not set(record['anchors'])<=p.keys():continue
                    if revisit and not(set(record['anchors'])&changed_points or
                            any(tuple(sorted(pair))in changed_distances for pair in combinations(record['anchors'],2))):continue
                    _due(deadline);future_checks+=1
                    bad=_future_triple(G,p,record,req,distance_cache,proximity)
                    if bad:break
                if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                for record in (r for block in future_records for r in block['quadruples']):
                    if revisit and not set(record['anchors'])<=p.keys():continue
                    if revisit and not set(record['anchors'])&changed_points:continue
                    _due(deadline);future_checks+=1
                    value=F.residual(p,record['anchors'],scalar(record['L']),scalar(record['R']),square=_square)
                    if value.is_finite()and not value.contains(0):
                        bad=dict(reason='future four-sphere compatibility',vertex=record['target'],anchors=record['anchors'],residual=_bounds(value));break
                if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                if proximity is not None and proximity.active:
                    bad=NF.check(p,NF.available(prepared._near_faces,len(steps)),square=_square,
                        range_of=_range,bounds=_bounds,deadline=deadline,proximity=proximity)
                    if bad:
                        bad['propagation']=proximity.summary(include_facts=True,include_proofs=True)
                        trace.append(dict(word=word,stage=stage,**bad));continue
                # Strict piercing needs only outward coordinate boxes. Keep
                # affine dependence for reconstruction; boxing this optional
                # exclusion can only retain more configurations.
                crossing_points={v:tuple(_range(x)for x in q)for v,q in p.items()}
                crossings=([dict(r,edges=[edge for edge in r['edges']if set(edge)<=p.keys()
                            and (set(r['face_vertices'])&changed_points or set(edge)&changed_points)])
                            for block in data['crossings']for r in block if set(r['face_vertices'])<=p.keys()]
                           if revisit else data['crossings'][stage])
                bad=X.check(crossing_points,crossings,deadline)
                if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                if revisit and proximity.pending:
                    # Finish the retained work queue before constructing more
                    # vertices or asking the parameter cover to subdivide.
                    # Consumer checks above can already settle this branch.
                    stack.append((stage,p,word,proximity,True));nodes-=1;continue
                if stage==len(steps):
                    if proximity is not None and proximity.height_facts and not proximity.active:
                        stack.append((stage,p,word,proximity,True));nodes-=1;continue
                    if hi-lo<=Fraction(1,65536):
                        crossing_points,bad=_contract_complete(G,crossing_points,data,
                            {pair:[_range(x)for x in rows]for pair,rows in req.items()},deadline,proximity)
                        if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                        if revisit:
                            boxed={v:tuple(space.constant(x)for x in q)for v,q in crossing_points.items()}
                            while True:
                                _due(deadline)
                                boxed,proximity,bad,statistics=PR.advance(boxed,proximity,prepared._proximity,req,G,space,deadline)
                                for key,value in statistics.items():
                                    if isinstance(value,(int,float)):proximity_stats[key]=proximity_stats.get(key,0)+value
                                if statistics.get('bound_changes',0):
                                    proximity_facts.append(dict(stage=stage,word=word,**proximity.summary()))
                                if bad or not proximity.pending:break
                            if bad:
                                bad['propagation']=proximity.summary(include_facts=True,include_proofs=True)
                                trace.append(dict(word=word,stage=stage,**bad));continue
                            crossing_points={v:tuple(_range(x)for x in q)for v,q in boxed.items()}
                            bad=NF.check(boxed,NF.available(prepared._near_faces,len(steps)),square=_square,
                                range_of=_range,bounds=_bounds,deadline=deadline,proximity=proximity)
                            if bad:
                                bad['propagation']=proximity.summary(include_facts=True,include_proofs=True)
                                trace.append(dict(word=word,stage=stage,**bad));continue
                        bad=X.check(crossing_points,
                            [r for block in data['crossings']for r in block]if revisit else crossings,deadline)
                        if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                    bad=K.check(crossing_points,data['kernel_faces'],deadline)
                    if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                    survivors.append(dict(word=word,known=sorted(p),points=_pack(p)))
                    # This interpreter only proves exclusions. One unresolved
                    # complete enclosure already retains the whole parameter
                    # cell, including every sibling sign. Further sibling
                    # work cannot turn that pending cell into an exclusion.
                    return result('pending','surviving enclosure; exact work still required')
                if capped:return result('pending','node allowance after retained-bound propagation; whole cell retained')
                step=steps[stage]
                if step['kind'] in ('sphere','contact') and step['vertex'] in p:
                    stack.append((stage+1,p,word+[dict(already_supplied=step['vertex'])],proximity,False));continue
                if step['kind']=='panel':
                    anchors=step['anchors']
                    if any(a not in p for a in anchors):return result('pending','saved panel anchors unavailable')
                    a,b,c=(p[v]for v in anchors);new=dict(p)
                    for v,xy in step['affine']:
                        x,y=map(scalar,xy);q=G.add(a,G.add(G.mul(x,G.sub(b,a)),G.mul(y,G.sub(c,a))))
                        if v in p and any(not(u-w).contains(0)for u,w in zip(p[v],q)):
                            bad=dict(reason='original regular panel disagreement',vertex=v);break
                        if v not in new:new[v]=q
                    if bad:trace.append(dict(word=word,stage=stage,**bad));continue
                    trace.append(dict(word=word,stage=stage,kind='panel',children=1));stack.append((stage+1,new,word+[dict(face=step['face'])],proximity,False))
                elif step['kind']=='contact':
                    v=step['vertex'];center=step['center']
                    if v in p:return result('pending','contact target already supplied')
                    constants={name:scalar(pair)for name,pair in step['contact_constants'].items()}
                    value=PC.evaluate(p,dict(witness=step['contact'],**constants),
                        intersect=_intersection,
                        restrict=lambda x,lo,hi:_intersection(x,_range(lo).union(_range(hi))),
                        positive=lambda x:x>0,square=_square,check_deadline=lambda:_due(deadline))
                    if value['status']=='pending':
                        if proximity is not None and proximity.height_facts and not proximity.active:
                            stack.append((stage,p,word,proximity,True));nodes-=1;continue
                        return result('pending',value['reason'])
                    if value['status']=='excluded':
                        trace.append(dict(word=word,stage=stage,kind='contact',**value));continue
                    if value['status']!='point' or value['target']!=v:raise ValueError('Changed contact result')
                    point=value['point']
                    if any(not x.is_finite()for x in point):
                        return result('pending','nonfinite contact enclosure; whole cell retained')
                    children,why=_sphere_box_cover([point],(p[center],),(arb(1),),dict(reason='unit contact ray'))
                    trace.append(dict(word=word,stage=stage,kind='contact',center=center,vertex=v,
                                      children=len(children),primitive=why))
                    if children:stack.append((stage+1,p|{v:children[0]},word+[dict(contact=center,vertex=v)],proximity,False))
                elif step['kind']=='sphere':
                    v=step['vertex'];anchors=step['anchors']
                    if v in p or any(a not in p for a in anchors):return result('pending','saved sphere labels unavailable')
                    chosen=None;near_deferred=False
                    for pivot in step['sphere_pivots']:
                        ids=pivot['anchors']
                        if any(a not in p for a in ids):return result('pending','prepared alternative sphere anchor unavailable')
                        record=next((r for r in step['proper_witnesses']if r['anchors']==list(ids)),None)
                        witness=record['witness']if record else None
                        if witness is not None and witness not in p:return result('pending','prepared properness witness unavailable')
                        ordered=pivot['ordered']
                        secant=None
                        if pivot['symmetric'] and h['kind']=='circle' and h['vertex'] in ordered[1:]:
                            fixed=next(j for j in ordered[1:]if j!=h['vertex'])
                            if fixed in secants:secant=dict(fixed=fixed,moving=h['vertex'],direction=secants[fixed])
                        if pivot['symmetric'] and secant is None:
                            transported=next((r for r in step.get('transported_secants',[])
                                if set(r['pair'])==set(ordered[1:]) and r['source_point'] in secants),None)
                            if transported is not None:
                                secant=dict(fixed=ordered[1],moving=ordered[2],direction=secants[transported['source_point']],
                                    rule='exact regular-panel transport of circle secant')
                        if pivot['symmetric'] and secant is None:
                            relation=next((r for r in step.get('reflection_directions', [])
                                           if set(r['pair'])==set(ordered[1:])),None)
                            if relation is not None:
                                x,y,z=(p[j]for j in relation['plane'])
                                secant=dict(fixed=ordered[1],moving=ordered[2],
                                            direction=G.cross(G.sub(y,x),G.sub(z,x)),
                                            rule='checked reflected regular face direction')
                        radii=[req[tuple(sorted((v,a)))][0]for a in ordered]
                        bound=next((r['gram_bound']for r in step['target_gram_bounds']if r['anchors']==list(ids)),None)
                        normal_cover=None
                        if pivot['symmetric'] and hi-lo<=Fraction(1,65536):
                            normal_cover,normal_proof=CN.normal(data['coincidence_normals'],v,ordered,
                                {a:tuple(_range(x)for x in q)for a,q in p.items()},f,chart,(lo,hi),deadline)
                            if normal_cover is not None:normal_cover=tuple(space.constant(x)for x in normal_cover)
                        children,why=_sphere(G,p,ordered,radii,req,witness,bound,
                                             symmetric=pivot['symmetric'],dot_bound=pivot['dot_bound'],secant=secant,
                                             proper_noncollinear=(set(ids)==set(anchors) and bool(step.get('noncollinearity'))),normal_cover=normal_cover,proximity=proximity,target=None,
                                             height_options=(data.get('height_relaxation') if data.get('height_relaxation') is not None and
                                                 sum('height_slice' in record for record in word)<data['height_relaxation']['max_lifts'] else None))
                        fact=why.get('height_bound')
                        if fact is not None and not fact.get('excluded'):
                            proximity=PR.retain_height(proximity,fact)
                        if normal_cover is not None:why['coincidence_normal']=normal_proof
                        near_deferred=near_deferred or why.get('near_anchor_deferred',False)
                        if children is not None and any(not x.is_finite()for q in children for x in q):
                            return result('pending','nonfinite sphere enclosure; whole cell and every sign retained')
                        if children is not None:chosen=(ordered,children,why);break
                    # Propagate a new necessary residual on the parent before
                    # duplicating its state into the two finite sign children.
                    # It also constrains anchors when no target is constructible.
                    height_pending=(proximity is not None and bool(proximity.height_facts)
                                    and (not proximity.active or bool(proximity.pending)))
                    if height_pending:
                        stack.append((stage,p,word,proximity,True));nodes-=1;continue
                    if chosen is None:
                        probe=_blocked_original_metric_check(G,p,stage,data,req,deadline,proximity)
                        if probe is not None:
                            trace.append(dict(word=word,stage=stage,kind='blocked_original_metric_probe',**probe))
                            if probe['excluded']:continue
                        if near_deferred:max_nodes=max(max_nodes,256)
                        # Cost-only trigger: broad cells keep the existing pending
                        # path. Narrow cells may expose a later contradiction
                        # through an all-rank enclosure, including singular loci.
                        if hi-lo>Fraction(1,65536) and not near_deferred:
                            trace.append(dict(word=word,stage=stage,kind='sphere_pending',vertex=v,primitive=why))
                            return result('pending','uncertain Gram; whole cell and every sign retained')
                        extensions,detail=_auxiliary_completion(G,p,v,data,req,scalar,deadline,proximity) if auxiliary or near_deferred else (None,None)
                        if extensions is not None:
                            trace.append(dict(word=word,stage=stage,children=len(extensions),**detail))
                            for choice,new in reversed(list(enumerate(extensions))):
                                stack.append((stage,new,word+[dict(auxiliary=detail['kind'],choice=choice)],proximity,False))
                            continue
                        children,why=_sphere_locus_box(p,v,req,space,proximity)
                        chosen=(anchors,children,why)
                    ids,children,why=chosen
                    trace.append(dict(word=word,stage=stage,kind='sphere',vertex=v,anchors=list(ids),children=len(children),primitive=why))
                    for sign,q in reversed(list(zip(why.get('retained_sign_slots',range(len(children))),children))):
                        branch=dict(vertex=v,branch=sign)
                        if 'height_relaxation' in why:
                            lifted_child=why['height_relaxation']['child_mapping'][sign]
                            branch.update(height_slice=lifted_child['interval'],height_sign=lifted_child['sign'],
                                height_interval=why['height_relaxation']['height_intervals'][lifted_child['interval']])
                        stack.append((stage+1,p|{v:q},word+[branch],proximity,False))
                else:raise ValueError('Unknown numerical construction operation')
            return result('pending','surviving enclosure; exact work still required')if survivors else result('excluded','every remaining proper finite branch contradicts original metric constraints')
    except TimeoutError as error:
        answer=result('pending',type(error).__name__+': '+str(error))
        answer['interrupted']=True
        return answer
    except ArithmeticError as error:
        return result('pending',type(error).__name__+': '+str(error))
