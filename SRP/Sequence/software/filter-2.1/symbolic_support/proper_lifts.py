"""Remove an impossible coincident branch of a three-sphere lift.

General rule.  Let a,b,c be the certified noncollinear centers of a new
vertex v. If a distinct already-determined vertex w has the same three
prescribed distances to a,b,c, then v is the reflection of w in their plane
in every proper realization. In the compiler's normalization,

    h_v = -((b-a) cross (c-a)) dot (w-a).

The old square-radius relation remains necessary, and h_v**2 > 0 excludes
the coplanar coincidence. If the centers have equal legs from one anchor
and the two corresponding radii agree, the reflected coordinates use

    v = 2*a - w + 2*m*(e+f)/(A + e.f),
    e=b-a, f=c-a, A=e.e=f.f, m=(|w-a|^2-|w-b|^2+A)/2.

This cancels the vanishing Gram factor when b approaches c, using only
checked exact distances. The original Gram and height conditions remain.
No tolerance, numerical identity, or particular
census observation is used. Unsupported chord alphabets leave the model
unchanged. This module never reads or writes census outputs.
"""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json


def _edge(a,b):
    return tuple(sorted((a,b)))


def _chord(n,gap):
    """Exact squared unit-face chords as a+b*sqrt(5)."""
    gap=min(gap,n-gap)
    if gap==1:return Q(1),Q(0)
    if n==10 and gap>1:
        return {2:(Q(5,2),Q(1,2)), 3:(Q(7,2),Q(3,2)),
                4:(Q(5),Q(2)), 5:(Q(6),Q(2))}[gap]
    if n==6 and gap in (2,3):return Q(gap+1),Q(0)
    if (n,gap)==(4,2):return Q(2),Q(0)
    if (n,gap)==(5,2):return Q(3,2),Q(1,2)
    raise ValueError('This exact chord implementation supports face sizes 3,4,5,6,10')


def _add(x,y):return x[0]+y[0],x[1]+y[1]
def _neg(x):return -x[0],-x[1]
def _sub(x,y):return _add(x,_neg(y))
def _scale(x,q):return x[0]*q,x[1]*q
def _mul(x,y):return x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def _div(x,y):
    den=y[0]*y[0]-5*y[1]*y[1]
    if not den:raise ZeroDivisionError('Zero element of Q(sqrt(5))')
    return _scale(_mul(x,(y[0],-y[1])),1/den)
def _sign(x):
    a,b=x
    if not b:return (a>0)-(a<0)
    if not a:return (b>0)-(b<0)
    if a>0 and b>0:return 1
    if a<0 and b<0:return -1
    comparison=a*a-5*b*b
    return ((comparison>0)-(comparison<0))*(1 if a>0 else -1)
def _record(x):return [str(q) for q in x]


def proper_contact_hypotheses(faces,stars,vertex,given,placed):
    """Check the combinatorial hypotheses of the general proper half-turn.

    Distinct labels represent distinct points in the proper realizations
    being tested. Opposite panels must meet only at their common vertex,
    so the reflected branch's shared interior segment is forbidden.
    All recorded indices refer to the supplied normalized faces.
    """
    def require(condition,message):
        if not condition:raise ValueError('Unverified proper contact: '+message)
    star=stars.get(vertex,[])
    require(len(star)==4,'the vertex must have four incident faces')
    rays=[row[0] for row in star];ids=[row[2] for row in star]
    require(len(set(rays+[vertex]))==5,'four distinct neighbor labels are required')
    require(len(set(ids))==4,'four distinct faces are required')
    require(set(ids)=={i for i,face in enumerate(faces) if vertex in face},
            'the star must contain every incident face')
    for i,(a,b,fi) in enumerate(star):
        require(b==rays[(i+1)%4],'the rays must follow the cyclic face order')
        face=faces[fi];j=face.index(vertex)
        require({a,b}=={face[j-1],face[(j+1)%len(face)]},
                'the rays must be the actual edges at the contact')
    sizes=[len(faces[i]) for i in ids]
    require(sizes[:2]==sizes[2:],'the sector angles must alternate')
    require(2*(sizes[0]+sizes[1])!=sizes[0]*sizes[1],
            'the two sector angles must not sum to pi')
    opposite=[]
    for i in range(2):
        intersection=set(faces[ids[i]]) & set(faces[ids[i+2]])
        require(intersection=={vertex},'opposite panels must share only the contact vertex')
        opposite.append(dict(faces=[ids[i],ids[i+2]],intersection=[vertex]))
    require(len(given)==2 and len(set(given))==2,'two distinct placed faces are required')
    pair=next((i for i in range(4) if {ids[i],ids[(i+1)%4]}==set(given)),None)
    require(pair is not None,'the given faces must be adjacent in the star')
    require(all(set(faces[i])<=placed for i in given),'both given faces must be fully placed')
    ordered_rays=[rays[(pair+i)%4] for i in range(4)]
    ordered_sizes=[sizes[(pair+i)%4] for i in range(4)]
    patch=sorted(set().union(*(set(faces[i]) for i in ids)))
    return dict(vertex=vertex,given_faces=list(given),cyclic_faces=ids,
        ordered_rays=ordered_rays,ordered_face_sizes=ordered_sizes,
        sector_angles_over_pi=[str(Q(n-2,n)) for n in ordered_sizes],
        angle_sum_over_pi=str(Q(ordered_sizes[0]-2,ordered_sizes[0])+
                              Q(ordered_sizes[1]-2,ordered_sizes[1])),
        opposite_face_pairs=opposite,patch_vertices=patch,
        patch_mask=sum(1<<v for v in patch),
        retained_rule='D=2*((A+C).B)/((A+C).(A+C))*(A+C)-B',
        rejected_branch=('repeated neighbor' if sizes[0]==sizes[1]
                         else 'overlap of opposite face interiors'),
        nonparallel_reason='A=C violates proper distinctness; A=-C contradicts angle sum != pi',
        scope='necessary for every proper realization; no convexity hypothesis')


def known_chords(faces):
    distances={}
    for face in faces:
        if len(face) not in (3,4,5,6,10) or len(set(face))!=len(face):
            raise ValueError('Unsupported or repeated-vertex face')
        for i,j in combinations(range(len(face)),2):
            key=_edge(face[i],face[j]);value=_chord(len(face),j-i)
            if key in distances and distances[key]!=value:
                raise ValueError('Conflicting prescribed chords')
            distances[key]=value
    return distances


def complete_distances(faces,labels,distances):
    """Complete distances to a planar regular face from any three of them.

    Squared distances to points in a plane are affine in the unknown point's
    two in-plane coordinates and squared norm. Three noncollinear anchors
    therefore determine distances to every other vertex of that same face.
    Only exact arithmetic in Q(sqrt(5)) is used; no embedding is selected.
    """
    known=dict(distances);proofs=[]
    zero=(Q(0),Q(0))
    def distance(a,b):return zero if a==b else known.get(_edge(a,b))
    changed=True
    while changed:
        changed=False
        for fi,face in enumerate(faces):
            # Three anchor rows are identities. Triangles have no fourth vertex.
            if len(face) == 3:
                continue
            for v in labels:
                if v in face:
                    continue
                anchors=[a for a in face if distance(v,a) is not None]
                if len(anchors)<3:continue
                a,b,c=anchors[:3]
                aa=distance(a,b);bb=distance(a,c)
                ab=_scale(_sub(_add(aa,bb),distance(b,c)),Q(1,2))
                gram=_sub(_mul(aa,bb),_mul(ab,ab))
                if _sign(gram) <= 0:
                    raise ArithmeticError('Regular-face anchor triangle must be noncollinear')
                ra,rb,rc=[distance(v,w) for w in (a,b,c)]
                m=_scale(_add(_sub(ra,rb),aa),Q(1,2))
                n=_scale(_add(_sub(ra,rc),bb),Q(1,2))
                for x in face:
                    if x in (a,b,c):
                        continue
                    ax=distance(a,x)
                    xe=_scale(_sub(_add(ax,aa),distance(x,b)),Q(1,2))
                    xf=_scale(_sub(_add(ax,bb),distance(x,c)),Q(1,2))
                    lam=_div(_sub(_mul(bb,xe),_mul(ab,xf)),gram)
                    mu=_div(_sub(_mul(aa,xf),_mul(ab,xe)),gram)
                    value=_sub(_add(ra,ax),_scale(_add(_mul(lam,m),_mul(mu,n)),2))
                    row=dict(face=fi,vertex=v,target=x,anchors=[a,b,c],
                             source_squared_distances=[_record(q) for q in (ra,rb,rc)],
                             affine_coefficients=[_record(lam),_record(mu)],
                             squared_distance=_record(value))
                    old=distance(v,x)
                    if old is not None:
                        if old!=value:
                            row['existing_squared_distance']=_record(old)
                            return known,proofs,dict(reason='inconsistent derived squared distance',witness=row)
                        continue
                    if _sign(value)<=0:
                        return known,proofs,dict(reason='nonpositive distance between distinct labels',witness=row)
                    known[_edge(v,x)]=value;proofs.append(row);changed=True
    return known,proofs,None


@lru_cache(maxsize=4)
def completed_face_metric(cycles):
    labels = sorted({v for face in cycles for v in face})
    return complete_distances(cycles, labels, known_chords(cycles))


def compile_with_distances(faces,schedule):
    """Compile the same fold schedule with proved distances in sphere pivots.

    Existing construction code is subclassed, never modified.  Only exact
    constant consequences of regular-face planarity are added to its distance
    lookup.  Their explicit closing equations are retained in the result.
    Returns (model, distance_report); call transform(model,faces) afterward
    to replace proper reflected lifts as well.
    """
    from .construction import ProperConstruction
    labels=sorted({v for face in faces for v in face})
    known,proofs,contradiction=completed_face_metric(tuple(map(tuple,faces)))
    class CompletedDistanceConstruction(ProperConstruction):
        def __init__(self,cycles,plan):
            super().__init__(cycles,plan)
            self.completed={_edge(self.index[a],self.index[b]):q for (a,b),q in known.items()}
            self.exact_constants={}
            self.sqrt5_node=None
            self.checked_contacts=[]
            for key in self.completed:self.lengths.setdefault(key,('derived',0))
        def contact_step(self,v,given):
            checked=proper_contact_hypotheses(self.faces,self.stars,v,given,set(self.pos))
            super().contact_step(v,given)
            self.checked_contacts.append(dict(checked,step=self.step))
        def rational(self,q):
            q=Q(q);a=self.c.atom(q.numerator)
            return a if q.denominator==1 else self.div(a,self.c.atom(q.denominator))
        def exact_constant(self,value):
            if value in self.exact_constants:return self.exact_constants[value]
            a,b=value
            gate=self.rational(a)
            if b:
                if self.sqrt5_node is None:
                    cot=self.c.node(('var','corner_5'))
                    self.sqrt5_node=self.mul(self.rational(Q(5,2)),self.sub(self.mul(cot,cot),self.c.one))
                gate=self.add(gate,self.mul(self.rational(b),self.sqrt5_node))
            self.exact_constants[value]=gate
            return gate
        def length(self,a,b):
            key=_edge(a,b)
            if key in self.completed:return self.exact_constant(self.completed[key])
            return super().length(a,b)

    construction=CompletedDistanceConstruction(faces,schedule)
    construction.run();rows=construction.closures()
    for i,proof in enumerate(proofs):
        v,w=(construction.index[proof[k]] for k in ('vertex','target'))
        key=_edge(v,w);delta=construction.minus(construction.pos[v],construction.pos[w])
        lhs=construction.dot(delta,delta);rhs=construction.length(v,w)
        row=dict(face=proof['face'],edge=[construction.labels[v],construction.labels[w]],
                 lhs=lhs,rhs=rhs,step=max(construction.arrival[v],construction.arrival[w]),
                 derived=True,derivation='regular-face distance completion',proof=i,
                 kind='joining_distance')
        if key in construction.fourth:
            row.update(construction.fourth[key]);row['kind']='fourth_neighbor'
        rows.append(row);construction.c.eq(lhs,rhs)
    if contradiction is not None:construction.c.positive(construction.c.zero)
    report=dict(rule='regular-face distance completion',derived=len(proofs),proofs=proofs,
                coefficient_basis='1,sqrt(5)',contradiction=contradiction,
                original_known_distances=len(known_chords(faces)),completed_known_distances=len(known))
    model=dict(schema='srp-completed-distance-fold-circuit-v1',
        faces_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
        labels=construction.labels,positions=[construction.pos[i] for i in range(len(construction.labels))],
        nodes=construction.c.nodes,assertions=list(dict.fromkeys(construction.c.assertions)),
        heights=construction.lift_inputs,seed_edges=construction.seed_edges,
        corner_constants=construction.corner_constants,closures=rows,
        gauge=dict(face=schedule['face'],first_edge=[construction.labels[i] for i in construction.faces[schedule['face']][:2]],
                   fixed_face_normal=[0,0,1]),distance_completion=report,
        proper_contacts=construction.checked_contacts,
        scope='Full proper fold construction with checked general contact transfers and exact planar-face distance consequences in sphere pivots')
    return model, report


class _DAG:
    def __init__(self):
        self.nodes=[];self.memo={}
        self.zero=self.node('int',0);self.one=self.node('int',1)
    def node(self,op,*args):
        if op in ('+','*'):args=tuple(sorted(args))
        if op=='+':
            if args[0]==self.zero:return args[1]
            if args[1]==self.zero:return args[0]
        if op=='-':
            if args[0]==args[1]:return self.zero
            if args[1]==self.zero:return args[0]
        if op=='*':
            if self.zero in args:return self.zero
            if args[0]==self.one:return args[1]
            if args[1]==self.one:return args[0]
        if op=='/' and args[1]==self.one:return args[0]
        key=(op,*args)
        if key not in self.memo:
            self.memo[key]=len(self.nodes);self.nodes.append(list(key))
        return self.memo[key]
    def sub(self,a,b):return self.node('-',a,b)
    def mul(self,a,b):return self.node('*',a,b)
    def minus(self,a,b):return [self.sub(x,y) for x,y in zip(a,b)]
    def dot(self,a,b):
        value=self.zero
        for x,y in zip(a,b):value=self.node('+',value,self.mul(x,y))
        return value
    def cross(self,a,b):
        return [self.sub(self.mul(a[1],b[2]),self.mul(a[2],b[1])),
                self.sub(self.mul(a[2],b[0]),self.mul(a[0],b[2])),
                self.sub(self.mul(a[0],b[1]),self.mul(a[1],b[0]))]


def transform(model,faces):
    """Return (new_model, report); caller retains original full face constraints.

    The input must be a fold circuit whose sphere centers already have a
    universal noncollinearity certificate. The normal planner checks this.
    A source coordinate is considered already determined only if every
    one of its original DAG nodes precedes the replaced height variable.
    """
    digest=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()
    if digest!=model['faces_sha256']:
        raise ValueError('Face list and circuit differ')
    report=dict(rule='proper three-sphere reflection',faces_sha256=digest,
                original_heights=len(model['heights']),applications=[])
    try:distances=known_chords(faces)
    except ValueError as error:
        report.update(status='unchanged',reason=str(error),remaining_heights=len(model['heights']))
        return dict(model),report
    distances,proofs,contradiction=completed_face_metric(tuple(map(tuple,faces)))
    report['distance_completion']=dict(derived=len(proofs),proofs=proofs,coefficient_basis='1,sqrt(5)')
    if contradiction is not None:
        result=dict(model, assertions=list(model['assertions']))
        zero=next(i for i,n in enumerate(model['nodes']) if tuple(n)==('int',0))
        result['assertions'].append(['>',zero,zero])
        report.update(status='empty',reason=contradiction['reason'],contradiction=contradiction,
                      remaining_heights=len(model['heights']))
        result['proper_lifts']=report
        return result,report
    coords=dict(zip(model['labels'],model['positions']))
    forced={};stable={}
    for h in model['heights']:
        v=h['vertex'];centers=h['centers']
        if len(set([v,*centers]))!=4:raise ValueError('Invalid sphere lift')
        profile=[distances.get(_edge(v,c)) for c in centers]
        if any(d is None for d in profile):raise ValueError('Missing prescribed sphere radius')
        candidates=[w for w in model['labels'] if w not in [v,*centers]
                    and max(coords[w])<h['node']
                    and [distances.get(_edge(w,c)) for c in centers]==profile]
        if candidates:
            w=min(candidates)
            forced[h['node']]=(h,w)
            report['applications'].append(dict(vertex=v,existing_vertex=w,centers=centers,
                old_height_node=h['node'],step=h['step'],
                squared_distance_profile=[[str(q) for q in d] for d in profile],
                coefficient_basis='1,sqrt(5)',
                justification='same three prescribed distances; properness forbids coincident intersection'))
            # A symmetric projection avoids dividing by the entire Gram
            # determinant. Only substitute coordinate gates created after h:
            # earlier/shared constant coordinates retain their original form.
            if len(set(coords[v]))==3 and min(coords[v])>h['node']:
                for a in centers:
                    b,c=[x for x in centers if x!=a]
                    A=distances.get(_edge(a,b))
                    R=distances.get(_edge(w,a))
                    B=distances.get(_edge(w,b))
                    if (A is not None and A==distances.get(_edge(a,c))
                            and B==distances.get(_edge(w,c))
                            and _sign(A)>0 and _sign(R)>0):
                        m=_scale(_add(_sub(R,B),A),Q(1,2))
                        stable[h['node']]=(a,b,c,A,R,B,m)
                        report['applications'][-1]['stable_reflection']=dict(
                            centers=[a,b,c],squared_legs=_record(A),
                            squared_radius_at_anchor=_record(R),
                            squared_radii_at_other_centers=_record(B),
                            projection_inner_product=_record(m),
                            denominator_lower_bound=_record(_div(_scale(_mul(m,m),2),R)),
                            formula='2*a-w+2*m*(b+c-2*a)/(A+(b-a).(c-a))',
                            justification='equal checked legs and radii; G>0 implies A+e.f>0')
                        break
    if not forced and not proofs:
        report.update(status='unchanged',remaining_heights=len(model['heights']))
        return dict(model),report
    dag=_DAG();mapping={};extra=[];coordinate_overrides={}
    def rational(q):
        q=Q(q)
        a=dag.node('int',q.numerator)
        return a if q.denominator==1 else dag.node('/',a,dag.node('int',q.denominator))
    sqrt5=None
    def constant(value):
        nonlocal sqrt5
        a,b=value
        if not b:return rational(a)
        if sqrt5 is None:
            # A decagonal chord can need sqrt(5) before a pentagon gate
            # appears in the original circuit. Intern the physical constant.
            cot=dag.node('var','corner_5')
            # cot(pi/5)^2=1+2/sqrt(5), hence (5/2)*(cot^2-1)=sqrt(5).
            sqrt5=dag.mul(rational(Q(5,2)),dag.sub(dag.mul(cot,cot),dag.one))
        return dag.node('+',rational(a),dag.mul(rational(b),sqrt5))
    for i,(op,*args) in enumerate(model['nodes']):
        if i in coordinate_overrides:
            mapping[i]=coordinate_overrides[i]
        elif i in forced:
            h,w=forced[i]
            a,b,c=[[mapping[j] for j in coords[v]] for v in h['centers']]
            known=[mapping[j] for j in coords[w]]
            normal=dag.cross(dag.minus(b,a),dag.minus(c,a))
            height=dag.sub(dag.zero,dag.dot(normal,dag.minus(known,a)))
            mapping[i]=height
            extra.append(['>',dag.mul(height,height),dag.zero])
            if i in stable:
                ca,cb,cc,A,R,B,m=stable[i]
                pa,pb,pc=[[mapping[j] for j in coords[x]] for x in (ca,cb,cc)]
                e,f=dag.minus(pb,pa),dag.minus(pc,pa)
                reflected=[dag.sub(dag.mul(rational(2),x),y) for x,y in zip(pa,known)]
                if _sign(m):
                    denominator=dag.node('+',constant(A),dag.dot(e,f))
                    extra.append(['>',denominator,dag.zero])
                    factor=dag.node('/',constant(_scale(m,2)),denominator)
                    reflected=[dag.node('+',x,dag.mul(factor,dag.node('+',y,z)))
                               for x,y,z in zip(reflected,e,f)]
                for old,new in zip(coords[h['vertex']],reflected):
                    if old in coordinate_overrides and coordinate_overrides[old]!=new:
                        raise ValueError('Incompatible reflected coordinate substitutions')
                    coordinate_overrides[old]=new
        elif op in ('+','-','*','/'):
            mapping[i]=dag.node(op,*(mapping[j] for j in args))
        else:mapping[i]=dag.node(op,*args)
    # Closure gate references change. All other modified arrays below
    # are rebuilt, and unchanged metadata can be shared across plans.
    result=dict(model, closures=[dict(row) for row in model['closures']])
    result['nodes']=dag.nodes
    result['positions']=[[mapping[i] for i in row] for row in model['positions']]
    result['assertions']=list(dict.fromkeys(tuple([op,mapping[a],mapping[b]]) for op,a,b in model['assertions']))
    result['assertions']=[list(row) for row in result['assertions']]+extra
    result['heights']=[dict(h,node=mapping[h['node']],radicand=mapping[h['radicand']])
                       for h in model['heights'] if h['node'] not in forced]
    gate_fields=('lhs','rhs','constant','coefficient','signed','norm','node','radicand')
    for row in result['closures']:
        for key in gate_fields:
            if key in row:row[key]=mapping[row[key]]
    new_positions=dict(zip(result['labels'],result['positions']))
    report['derived_equality_gates']=[]
    for proof_index,proof in enumerate(proofs):
        v,x=proof['vertex'],proof['target']
        delta=dag.minus(new_positions[v],new_positions[x])
        lhs=dag.dot(delta,delta)
        rhs=constant(tuple(Q(q) for q in proof['squared_distance']))
        result['assertions'].append(['=',lhs,rhs])
        report['derived_equality_gates'].append(dict(proof=proof_index,lhs=lhs,rhs=rhs,edge=[v,x]))
        result['closures'].append(dict(kind='joining_distance',face=proof['face'],edge=[v,x],
            lhs=lhs,rhs=rhs,step=max((h['step'] for h in model['heights']),default=-1),
            derived=True,derivation='regular-face distance completion',proof=proof_index))
    for row in report['applications']:
        row['forced_height_node']=mapping[row['old_height_node']]
    report.update(status='transformed',remaining_heights=len(result['heights']),
                  stable_reflections=len(stable),replaced_coordinate_gates=len(coordinate_overrides))
    result['proper_lifts']=report
    result['scope']=model.get('scope','')+'; equal-distance proper lifts use their forced reflected intersection'
    return result,report
