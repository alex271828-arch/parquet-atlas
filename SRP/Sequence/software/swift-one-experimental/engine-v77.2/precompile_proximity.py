"""Branch-local persistent necessary constraints after a proved close pair.

Distances, coordinate boxes and pair-vector boxes use outward 2^-40 endpoints.
This finite conservative lattice prevents roundoff-sized propagation churn.
No equality or orientation is inferred from closeness. Immutable states may be
shared by sibling branches; each advance builds a private successor. Pending
queue entries survive an allowance/deadline stop and are never an exclusion.
"""
from collections import deque
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import combinations
from math import isqrt
from time import monotonic
from types import MappingProxyType
import json
from flint import arb

BITS=40
SCALE=1<<BITS
MAX_WORK=4096


def _range(x):return x.range if hasattr(x,'range')else x
def _pair(a,b):return (a,b)if a<b else(b,a)
def _ball(pair):
    a,b=map(Fraction,pair)
    return (arb(a.numerator)/a.denominator).union(arb(b.numerator)/b.denominator)
def _tick_bound(x,upper=False):
    m,e=x.man_exp();m=int(m);shift=int(e)+BITS
    if shift>=0:return m<<shift
    return -((-m)>>(-shift))if upper else m>>(-shift)
def _quant(x):
    x=_range(x)
    if not x.is_finite():return None
    return (_tick_bound(x.lower()),_tick_bound(x.upper(),True))
def _tick_ball(lo,hi):return (arb(lo)/SCALE).union(arb(hi)/SCALE)
def _box_ball(box):return tuple(_tick_ball(*x)for x in box)
def _text(t):return str(Fraction(t,SCALE))
def _neg(box):return tuple((-hi,-lo)for lo,hi in box)
def _sum(a,b):return tuple((x[0]+y[0],x[1]+y[1])for x,y in zip(a,b))
def _norm(box):
    low=sum(0 if lo<=0<=hi else min(lo*lo,hi*hi)for lo,hi in box)
    high=sum(max(lo*lo,hi*hi)for lo,hi in box)
    root=isqrt(high)
    return isqrt(low),root+(root*root<high)
def _length_squared(value):
    value=_range(value)
    if not value.is_finite()or value.upper()<0:return None
    lo=max(arb(0),value.lower());hi=value.upper()
    return max(0,_tick_bound(lo.sqrt().lower())),_tick_bound(hi.sqrt().upper(),True)


@dataclass(frozen=True)
class Proof:
    rule:str
    support:tuple
    bound:tuple
    parents:tuple=()


@dataclass(frozen=True)
class Distance:
    lower:int
    upper:int
    proof:int


@dataclass(frozen=True)
class Vector:
    box:tuple
    proof:int


@dataclass(frozen=True)
class HeightFact:
    key:tuple
    coefficients:tuple
    squared_norm:tuple
    source:str
    proof:object=None
    prior:tuple=()
    parents:tuple=()

    def as_dict(self):
        value=json.loads(self.source)
        value['coefficients']=[[v,str(c)]for v,c in self.coefficients]
        value['squared_norm']=[str(x)for x in self.squared_norm]
        if self.prior:value['retained_premises']=[json.loads(x)for x in self.prior]
        if self.proof is not None:value['persistent_proof_id']=self.proof
        return value


def retain_height(state,fact):
    """Retain a proved bounded affine identity, without activating work.

    A key never changes its fixed coefficients. Repeated compatible facts
    intersect their norm bounds; incompatible coefficient choices are ignored.
    The input document is copied into an immutable serialized proof premise.
    """
    if fact.get('excluded'):raise ValueError('An excluded height fact is not a retained constraint')
    key=tuple(fact['key']);coefficients=tuple((int(v),Fraction(c))for v,c in fact['coefficients'])
    if len({v for v,c in coefficients})!=len(coefficients):raise ValueError('Repeated affine label')
    if sum((c for v,c in coefficients),Fraction(0))!=0:raise ValueError('Affine residual must be translation invariant')
    lo,hi=map(Fraction,fact['squared_norm'])
    if lo<0 or hi<lo:raise ValueError('Invalid nonnegative squared residual interval')
    state=state if state is not None else State()
    facts=dict(state.height_facts or {});old=facts.get(key)
    if old is not None:
        if dict(old.coefficients)!=dict(coefficients):return state
        lo=max(lo,old.squared_norm[0]);hi=min(hi,old.squared_norm[1])
        if (lo,hi)==old.squared_norm:return state
        source=json.dumps(fact,sort_keys=True,separators=(',',':'))
        coefficients=old.coefficients
    else:source=json.dumps(fact,sort_keys=True,separators=(',',':'))
    # Empty intersections are preserved and reported on activation; they are
    # never silently widened or turned into an equality.
    facts[key]=HeightFact(key,coefficients,(lo,hi),source,prior=()if old is None else old.prior+(old.source,),
                          parents=()if old is None or old.proof is None else(old.proof,))
    pending=state.pending
    if state.active and ('h',key)not in pending:pending=pending+(('h',key),)
    return replace(state,revision=state.revision+1,height_facts=MappingProxyType(facts),pending=pending)


@dataclass(frozen=True)
class Config:
    vertices:tuple
    initial:object
    proofs:tuple
    relations:tuple
    by_vertex:object
    inconsistent:object=None


def prepare(data):
    """Compile immutable original metric and regular-panel identities once."""
    vertices=tuple(sorted(set().union(*(set(f)for f in data['faces']))))
    initial={};proofs=[];inconsistent=None
    for pair,rows in data.get('radii',[]):
        key=_pair(*pair)
        for row in rows:
            value=_length_squared(_ball(row))
            if value is None:continue
            lo,hi=value
            if key in initial:lo=max(lo,initial[key].lower);hi=min(hi,initial[key].upper)
            proofs.append(Proof('original prescribed chord',key,(lo,hi)))
            initial[key]=Distance(lo,hi,len(proofs)-1)
            if lo>hi:inconsistent=dict(reason='inconsistent original distance bounds',pair=list(key))
    # One certified anchor triple per original panel suffices; all target
    # identities are invertible as necessary linear equations when c!=0.
    panels={}
    for record in list(data.get('steps',[]))+list(data.get('auxiliary_panels',[])):
        if 'affine'in record and 'face'in record:panels.setdefault(record['face'],record)
    relations=[];by_vertex={v:[]for v in vertices}
    for face,record in sorted(panels.items()):
        a,b,c=record['anchors']
        for target,xy in record['affine']:
            if target in (a,b,c):continue
            x,y=map(_ball,xy)
            coefficients=((target,arb(1)),(a,x+y-1),(b,-x),(c,-y))
            index=len(relations);relations.append((face,coefficients))
            for v,_ in coefficients:by_vertex[v].append(index)
    return Config(vertices,MappingProxyType(initial),tuple(proofs),tuple(relations),
                  MappingProxyType({v:tuple(rows)for v,rows in by_vertex.items()}),inconsistent)


@dataclass(frozen=True)
class State:
    active:bool=False
    revision:int=0
    distances:object=None
    vectors:object=None
    boxes:object=None
    proofs:tuple=()
    pending:tuple=()
    observed:object=None
    near_pairs:frozenset=frozenset()
    height_facts:object=None

    def height_fact(self,key):
        fact=(self.height_facts or {}).get(tuple(key))
        return None if fact is None else fact.as_dict()

    def distance2(self,a,b):
        if a==b:return arb(0)
        record=None if not self.active else self.distances.get(_pair(a,b))
        if record is None:return None
        return (arb(record.lower*record.lower)/(SCALE*SCALE)).union(
            arb(record.upper*record.upper)/(SCALE*SCALE))

    def distance2_upper(self,a,b):
        if a==b:return Fraction(0)
        record=None if not self.active else self.distances.get(_pair(a,b))
        return None if record is None else Fraction(record.upper*record.upper,SCALE*SCALE)

    def upper_bound(self,a,b):
        if a==b:return arb(0)
        record=None if not self.active else self.distances.get(_pair(a,b))
        return None if record is None else arb(record.upper)/SCALE

    def bound_proof(self,a,b):
        record=None if not self.active else self.distances.get(_pair(a,b))
        if record is None:return None
        proof=self.proofs[record.proof]
        result=dict(pair=list(_pair(a,b)),distance=[_text(record.lower),_text(record.upper)],
                    squared_upper=str(self.distance2_upper(a,b)),proof_id=record.proof,
                    rule=proof.rule,support=list(proof.support),parents=list(proof.parents),
                    revision=self.revision,outward_grid='1/'+str(SCALE))
        vector=self.vectors.get(_pair(a,b))
        if vector is not None:result['pair_vector']=[[_text(lo),_text(hi)]for lo,hi in vector.box]
        return result

    def summary(self,include_facts=False,include_proofs=False):
        result=dict(active=self.active,revision=self.revision,pending=len(self.pending),
                    distance_facts=0 if not self.active else len(self.distances),
                    vector_facts=0 if not self.active else len(self.vectors),
                    near_pairs=[self.bound_proof(*p)for p in sorted(self.near_pairs)],
                    quiescent=not self.pending,outward_grid='1/'+str(SCALE))
        result['height_facts']=[fact.as_dict()for fact in (self.height_facts or {}).values()]
        if include_facts and self.active:
            result['distances']=[self.bound_proof(*p)for p in sorted(self.distances)]
            result['coordinate_boxes']={str(v):[[_text(lo),_text(hi)]for lo,hi in r.box]
                                        for v,r in self.boxes.items()}
        if include_proofs:
            result['proofs']=[dict(rule=p.rule,support=list(p.support),bound=p.bound,
                                   parents=list(p.parents))for p in self.proofs]
        return result


def advance(p,state,data,req,G,space,deadline,*,max_work=MAX_WORK,activate_height=False):
    """Advance necessary constraints; return points,state,contradiction,stats.

    data is Config returned by prepare. req/G/space are accepted for the common
    interpreter API; all original metric constants are bound in Config.
    """
    began=monotonic();stats=dict(calls=1,trigger_tests=0,trigger_axis_rejections=0,
        activations=0,distance_updates=0,vector_updates=0,coordinate_updates=0,
        relation_checks=0,queue_pops=0,new_near_pairs=0,bound_changes=0,pending=0,
        height_checks=0,height_updates=0,height_activations=0)
    old_observed={}if state is None or state.observed is None else state.observed
    changed={v for v,q in p.items()if old_observed.get(v)is not q}
    active=state is not None and state.active
    height_trigger=bool(activate_height and state is not None and state.height_facts)
    trigger=None
    if not active and not height_trigger:
        epsilon=arb(1)/100;ranges={v:tuple(_range(x)for x in q)for v,q in p.items()}
        scan_interrupted=False
        for index,(a,b)in enumerate(combinations(sorted(p),2)):
            if not({a,b}&changed):continue
            if index%32==0 and monotonic()>=deadline:scan_interrupted=True;break
            original=data.initial.get((a,b))
            if original is not None and original.lower*100>SCALE:continue
            stats['trigger_tests']+=1
            if any((x-y)>epsilon or(x-y)<-epsilon for x,y in zip(ranges[a],ranges[b])):
                stats['trigger_axis_rejections']+=1;continue
            box=[]
            for x,y in zip(p[a],p[b]):
                bound=_quant(x-y)
                if bound is None or max(abs(bound[0]),abs(bound[1]))*100>SCALE:break
                box.append(bound)
            if len(box)==3 and _norm(tuple(box))[1]*100<=SCALE:
                trigger=(a,b);break
        if trigger is None:
            result=replace(state if state is not None else State(),
                           observed=MappingProxyType(dict(old_observed)if scan_interrupted else dict(p)))
            stats['trigger_scan_interrupted']=int(scan_interrupted)
            stats['seconds']=monotonic()-began
            return p,result,None,stats
        stats['activations']=1;active=True;changed=set(p)
    elif not active:
        stats['activations']=1;stats['height_activations']=1;active=True;changed=set(p)
    work=dict(p)
    distances=dict(state.distances)if state is not None and state.active else dict(data.initial)
    vectors=dict(state.vectors)if state is not None and state.active else {}
    boxes=dict(state.boxes)if state is not None and state.active else {}
    proofs=list(state.proofs)if state is not None and state.active else list(data.proofs)
    queue=deque(state.pending)if state is not None and state.active else deque()
    queued=set(queue);bad=data.inconsistent;revision=0 if state is None else state.revision
    old_near=frozenset()if state is None else state.near_pairs
    height_facts=dict(state.height_facts or {})if state is not None else {}
    relations=list(data.relations);by_vertex={v:list(rows)for v,rows in data.by_vertex.items()}
    height_indices={};height_by_pair={}
    for key,fact in height_facts.items():
        index=len(relations);height_indices[key]=index
        coefficients=tuple((v,_ball((c,c)))for v,c in fact.coefficients if c)
        relations.append((key,coefficients))
        for v,c in coefficients:by_vertex.setdefault(v,[]).append(index)
        for (a,ca),(b,cb)in combinations(coefficients,2):height_by_pair.setdefault(_pair(a,b),[]).append(key)

    def enqueue(item):
        if item not in queued:queued.add(item);queue.append(item)
    def proof(rule,support,bound,parents=()):
        proofs.append(Proof(rule,tuple(support),tuple(bound),tuple(parents)));return len(proofs)-1
    def getd(a,b):return Distance(0,0,-1)if a==b else distances.get(_pair(a,b))
    def getv(a,b):
        if a==b:return Vector(((0,0),)*3,-1)
        r=vectors.get(_pair(a,b))
        return r if r is None or a<b else Vector(_neg(r.box),r.proof)
    def conflict(reason,support,parents):
        nonlocal bad
        if bad is None:bad=dict(reason=reason,support=list(support),proof_ids=[x for x in parents if x>=0])
    def merge_d(a,b,lo,hi,rule,parents=()):
        nonlocal revision
        if bad is not None:return
        lo=max(0,lo);key=_pair(a,b);old=getd(a,b)
        if old is not None:lo=max(lo,old.lower);hi=min(hi,old.upper)
        if lo>hi:conflict('persistent distance contradiction',key,parents+(()if old is None else(old.proof,)));return
        if a==b or(old is not None and lo==old.lower and hi==old.upper):return
        ident=proof(rule,key,(lo,hi),parents+(()if old is None else(old.proof,)))
        distances[key]=Distance(lo,hi,ident);revision+=1;stats['distance_updates']+=1;enqueue(('d',)+key)
    def merge_v(a,b,box,rule,parents=()):
        nonlocal revision
        if bad is not None:return
        if a>b:box=_neg(box)
        key=_pair(a,b);old=getv(*key)
        if old is not None:box=tuple((max(x[0],y[0]),min(x[1],y[1]))for x,y in zip(box,old.box))
        if any(lo>hi for lo,hi in box):conflict('persistent pair-vector contradiction',key,parents+(()if old is None else(old.proof,)));return
        if a==b or(old is not None and box==old.box):return
        ident=proof(rule,key,box,parents+(()if old is None else(old.proof,)))
        vectors[key]=Vector(box,ident);revision+=1;stats['vector_updates']+=1;enqueue(('v',)+key)
    def merge_p(v,box,rule,parents=()):
        nonlocal revision
        if bad is not None:return
        old=boxes.get(v)
        if old is not None:box=tuple((max(x[0],y[0]),min(x[1],y[1]))for x,y in zip(box,old.box))
        if any(lo>hi for lo,hi in box):conflict('persistent coordinate-box contradiction',(v,),parents+(()if old is None else(old.proof,)));return
        if old is not None and box==old.box:return
        ident=proof(rule,(v,),box,parents+(()if old is None else(old.proof,)))
        boxes[v]=Vector(box,ident);revision+=1;stats['coordinate_updates']+=1;enqueue(('p',v))
    def schedule_height(key):
        enqueue(('h',key));index=height_indices[key]
        enqueue(('r',index,None))
        for z in work:enqueue(('r',index,z))
    def height_proof(key):
        fact=height_facts[key]
        if fact.proof is None:
            ident=proof('proved bounded affine residual',(fact.source,)+fact.prior,
                        tuple(str(q)for q in fact.squared_norm),fact.parents)
            fact=replace(fact,proof=ident);height_facts[key]=fact
        return fact
    def merge_h(key,value,parents):
        nonlocal revision
        fact=height_proof(key);quant=_quant(value)
        if quant is None:return
        lo=max(Fraction(0),fact.squared_norm[0],Fraction(quant[0],SCALE))
        hi=min(fact.squared_norm[1],Fraction(quant[1],SCALE))
        if lo>hi:
            conflict('persistent bounded affine norm contradiction',key,parents+(fact.proof,));return
        if (lo,hi)==fact.squared_norm:return
        ident=proof('affine squared norm from pair distances',key,(str(lo),str(hi)),parents+(fact.proof,))
        height_facts[key]=replace(fact,squared_norm=(lo,hi),proof=ident)
        revision+=1;stats['height_updates']+=1;schedule_height(key)
    # Changed immutable point tuples identify newly supplied/reboxed coordinates.
    for v in changed:
        if monotonic()>=deadline:enqueue(('raw',v));continue
        box=tuple(_quant(x)for x in work[v])
        if all(x is not None for x in box):merge_p(v,box,'whole coordinate enclosure')
    for a,b in combinations(sorted(work),2):
        if not({a,b}&changed):continue
        if monotonic()>=deadline:enqueue(('raw',a));enqueue(('raw',b));continue
        box=tuple(_quant(x-y)for x,y in zip(work[a],work[b]))
        if all(x is not None for x in box):merge_v(a,b,box,'whole affine pair-vector enclosure')
    if trigger is not None or height_trigger and not(state is not None and state.active):
        for pair in distances:enqueue(('d',)+pair)
    for key,fact in height_facts.items():
        if fact.proof is None:schedule_height(key)
    for v in changed:
        for relation in by_vertex.get(v,()):
            enqueue(('r',relation,None))
            for z in work:enqueue(('r',relation,z))

    def apply_box(v):
        if v not in boxes:return
        values=[]
        for x,bound in zip(work[v],_box_ball(boxes[v].box)):
            if hasattr(x,'restrict_range'):value=x.restrict_range(bound)
            else:
                try:value=x.intersection(bound)
                except ValueError:value=None
            if value is None:conflict('persistent coordinate restriction is empty',(v,),(boxes[v].proof,));return
            values.append(value)
        work[v]=tuple(values)

    while queue and bad is None and stats['queue_pops']<max_work:
        if monotonic()>=deadline:break
        item=queue.popleft();queued.remove(item);stats['queue_pops']+=1;kind=item[0]
        if kind=='raw':
            v=item[1]
            box=tuple(_quant(x)for x in work[v])
            if all(x is not None for x in box):merge_p(v,box,'resumed whole coordinate enclosure')
            for j in work:
                if j==v:continue
                box=tuple(_quant(x-y)for x,y in zip(work[v],work[j]))
                if all(x is not None for x in box):merge_v(v,j,box,'resumed affine pair-vector enclosure')
        elif kind=='d':
            a,b=item[1:];ab=getd(a,b)
            for key in height_by_pair.get(_pair(a,b),()):enqueue(('h',key))
            for k in data.vertices:
                if k in(a,b):continue
                ak,bk=getd(a,k),getd(b,k)
                if bk is not None:
                    merge_d(a,k,max(ab.lower-bk.upper,bk.lower-ab.upper,0),ab.upper+bk.upper,
                            'triangle and reverse triangle',(ab.proof,bk.proof))
                if ak is not None:
                    merge_d(b,k,max(ab.lower-ak.upper,ak.lower-ab.upper,0),ab.upper+ak.upper,
                            'triangle and reverse triangle',(ab.proof,ak.proof))
            vector=getv(a,b)
            if vector is not None:
                merge_v(a,b,tuple((max(lo,-ab.upper),min(hi,ab.upper))for lo,hi in vector.box),
                        'coordinate difference bounded by distance',(vector.proof,ab.proof))
        elif kind=='v':
            a,b=item[1:];ab=getv(a,b);lo,hi=_norm(ab.box)
            merge_d(a,b,lo,hi,'norm of persistent pair-vector',(ab.proof,))
            if a in boxes and b in boxes:
                merge_v(a,b,_sum(boxes[a].box,_neg(boxes[b].box)),
                        'difference of persistent coordinate boxes',(boxes[a].proof,boxes[b].proof))
                merge_p(a,_sum(boxes[b].box,ab.box),'pair-vector coordinate contraction',(boxes[b].proof,ab.proof))
                merge_p(b,_sum(boxes[a].box,_neg(ab.box)),'pair-vector coordinate contraction',(boxes[a].proof,ab.proof))
            for k in work:
                if k in(a,b):continue
                ak,bk=getv(a,k),getv(b,k)
                if bk is not None:merge_v(a,k,_sum(ab.box,bk.box),'pair-vector addition',(ab.proof,bk.proof))
                if ak is not None:merge_v(b,k,_sum(_neg(ab.box),ak.box),'pair-vector addition',(ab.proof,ak.proof))
            for v,z in ((a,b),(b,a)):
                for relation in by_vertex.get(v,()):enqueue(('r',relation,z))
        elif kind=='p':
            v=item[1];apply_box(v)
            for j in work:
                if j==v or j not in boxes:continue
                merge_v(v,j,_sum(boxes[v].box,_neg(boxes[j].box)),
                        'difference of persistent coordinate boxes',(boxes[v].proof,boxes[j].proof))
                distance=getd(v,j)
                if distance is not None:
                    cube=((-distance.upper,distance.upper),)*3
                    merge_p(v,_sum(boxes[j].box,cube),'distance coordinate contraction',(boxes[j].proof,distance.proof))
            for relation in by_vertex.get(v,()):enqueue(('r',relation,None))
        elif kind=='h':
            key=item[1];fact=height_proof(key);stats['height_checks']+=1
            if fact.squared_norm[0]>fact.squared_norm[1]:
                conflict('incompatible retained affine norm bounds',key,(fact.proof,));continue
            terms=[]
            for (a,ca),(b,cb)in combinations(fact.coefficients,2):
                coefficient=-ca*cb
                if not coefficient:continue
                distance=getd(a,b)
                value=None if distance is None else _ball((
                    Fraction(distance.lower**2,SCALE*SCALE),Fraction(distance.upper**2,SCALE*SCALE)))
                terms.append((_pair(a,b),coefficient,value,distance))
            parents=tuple(r.proof for pair,c,value,r in terms if r is not None and r.proof>=0)
            if all(value is not None for pair,c,value,r in terms):
                total=sum((_ball((c,c))*value for pair,c,value,r in terms),arb(0))
                merge_h(key,total,parents)
                if bad is not None:continue
                fact=height_facts[key]
            bound=_ball(fact.squared_norm)
            for index,(pair,coefficient,value,record)in enumerate(terms):
                others=[term for j,term in enumerate(terms)if j!=index]
                if any(q is None for ij,c,q,r in others):continue
                rest=sum((_ball((c,c))*q for ij,c,q,r in others),arb(0))
                candidate=(bound-rest)/_ball((coefficient,coefficient))
                if candidate.upper()<0:
                    conflict('affine norm forces negative squared distance',pair,parents+(fact.proof,));break
                length=_length_squared(candidate)
                if length is not None:merge_d(*pair,*length,'bounded affine norm backward distance',parents+(fact.proof,))
        elif kind=='r':
            index,z=item[1:];face,coefficients=relations[index]
            height=index>=len(data.relations)
            if height:
                fact=height_proof(face)
                if fact.squared_norm[1]<0:
                    conflict('negative retained affine norm',face,(fact.proof,));continue
                radius=_length_squared(_ball((0,fact.squared_norm[1])))[1]
                rhs=_tick_ball(-radius,radius)
            else:rhs=arb(0)
            if any(v not in work for v,_ in coefficients)or(z is not None and z not in work):continue
            records={v:boxes.get(v)if z is None else getv(v,z)for v,_ in coefficients}
            if any(r is None for r in records.values()):continue
            stats['relation_checks']+=1
            for target,coefficient in coefficients:
                if coefficient.contains(0):continue
                candidate=[]
                for axis in range(3):
                    total=arb(0)
                    for v,c in coefficients:
                        if v!=target:total+=c*_tick_ball(*records[v].box[axis])
                    value=_quant((rhs-total)/coefficient)
                    if value is None:break
                    candidate.append(value)
                if len(candidate)!=3:continue
                parents=tuple(r.proof for r in records.values()if r.proof>=0)
                if height:parents=parents+(fact.proof,)
                if z is None:merge_p(target,tuple(candidate),
                    'bounded affine residual coordinate contraction'if height else'original regular-panel affine identity',parents)
                else:merge_v(target,z,tuple(candidate),
                    'bounded affine residual on pair-vectors'if height else'original panel identity on pair-vectors',parents)
    # Materialize every established coordinate box even if its p-event remains
    # queued. The event itself stays pending to continue recursive consequences.
    for v in work:
        if v in boxes:apply_box(v)
    near=frozenset(pair for pair,r in distances.items()if r.upper*100<=SCALE)
    result=State(True,revision,MappingProxyType(distances),MappingProxyType(vectors),
                 MappingProxyType(boxes),tuple(proofs),tuple(queue),
                 MappingProxyType(dict(work)),near,MappingProxyType(height_facts))
    stats['new_near_pairs']=len(near-old_near);stats['pending']=len(queue)
    stats['bound_changes']=revision-(0 if state is None else state.revision)
    stats['seconds']=monotonic()-began
    if bad is not None:bad=dict(bad,proximity_revision=revision,pending=len(queue))
    return work,result,bad,stats
