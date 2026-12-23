"""Shared exact necessary geometry for regular-face realization routes.

All distances are pairs of Fractions a,b denoting a+b*sqrt(5).  Facts are
input consequences, independent of construction order, coordinates or signs.
The caller decides whether to use completed distances for construction or
only as supplemental necessary checks. Existing charts must retain their
original construction policy when resuming saved search domains.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations
from functools import lru_cache
from copy import deepcopy
from dataclasses import dataclass
from types import MappingProxyType


@dataclass(frozen=True)
class RuleSpec:
    """A rule's public contract and the predicate its application produces.

    Adapters dispatch on ``effect`` from this registry. An application cannot
    supply or override its own effect. Mathematical derivation functions stay
    separate from numeric evaluation and from construction scheduling.
    """
    rule_id: str
    effect: str
    operand_count: int
    parameter_count: int
    hypotheses: tuple
    conclusion: str
    requires_proper_embedding: bool


RULES = MappingProxyType({spec.rule_id: spec for spec in (
    RuleSpec('planar-face-distance', 'distance', 2, 1,
             ('planar regular face', 'three noncollinear face anchors',
              'exact distances to the anchors'),
             'The remaining squared distance equals the exact derived value.', False),
    RuleSpec('distinct-equal-distance-centres', 'coplanarity', 4, 0,
             ('two distinct vertex labels', 'equal exact distance profiles to four anchors'),
             'The four anchors lie in one perpendicular-bisector plane.', True),
    RuleSpec('inconsistent-face-distances', 'contradiction', 0, 0,
             ('exact planar-face distance completion',
              'inconsistent known distance or nonpositive distance between distinct labels'),
             'No proper realization satisfies the face-derived distance equations.', True),
    RuleSpec('proper-alternating-contact', 'contact-transfer', 5, 0,
             ('four cyclically incident panels with alternating sector angles',
              'sector angles are not supplementary',
              'opposite panels meet only at the contact vertex',
              'two adjacent panels are placed'),
             'The fourth ray is the proper half-turn continuation of the third.', True),
    RuleSpec('proper-three-centre-reflection', 'reflection-transfer', 5, 0,
             ('distinct target and placed vertex labels', 'three noncollinear centres',
              'the two vertices have equal exact radii to the centres'),
             'The target is the reflection of the placed vertex in the centre plane.', True),
)})


def _freeze(value):
    if isinstance(value, dict):
        return ('mapping', tuple((key, _freeze(v)) for key, v in value.items()))
    if isinstance(value, (list, tuple)):
        return ('sequence', tuple(_freeze(v) for v in value))
    return ('value', value)


def _thaw(value):
    kind, data = value
    if kind == 'mapping':return {key: _thaw(v) for key, v in data}
    if kind == 'sequence':return [_thaw(v) for v in data]
    return str(data) if isinstance(data,Q) else data


@dataclass(frozen=True)
class RuleApplication:
    """An immutable checked consequence, independent of any solver chart.

    ``exact_parameters`` contains Q(sqrt(5)) pairs; a distance application has
    exactly ``(squared_distance_pair,)``. The immutable witness is the checked
    face/radius provenance, available as ordinary data through ``as_data``.
    """
    rule_id: str
    operands: tuple
    exact_parameters: tuple = ()
    witness: tuple = ('mapping', ())

    def __post_init__(self):
        spec = RULES[self.rule_id]
        if len(self.operands) != spec.operand_count or len(self.exact_parameters) != spec.parameter_count:
            raise ValueError('Rule application does not match its declared operands/parameters')
        if any(not isinstance(pair, tuple) or len(pair) != 2 for pair in self.exact_parameters):
            raise ValueError('Exact parameters must be Q(sqrt(5)) pairs')

    @property
    def kind(self):return RULES[self.rule_id].effect

    def as_data(self):
        return dict(rule=self.rule_id, effect=self.kind, operands=list(self.operands),
                    exact_parameters=[_record(q) for q in self.exact_parameters],
                    witness=_thaw(self.witness))


def distance_applications(proofs):
    for proof in proofs:
        value=tuple(Q(q) for q in proof['squared_distance'])
        yield RuleApplication('planar-face-distance',
                              _edge(proof['vertex'],proof['target']), (value,), _freeze(proof))


def coplanarity_applications(distances,labels,limit=512):
    rows,limited=coplanarity_witnesses(distances,labels,limit)
    return (tuple(RuleApplication('distinct-equal-distance-centres',tuple(row['anchors']),
                                  witness=_freeze(row)) for row in rows), limited)


def rule_applications(completed,labels,proofs,contradiction):
    """One consequence stream consumed by every representation adapter."""
    if contradiction is not None:
        return (RuleApplication('inconsistent-face-distances',(),witness=_freeze(contradiction)),)
    planes,_=coplanarity_applications(completed,labels)
    return (*distance_applications(proofs), *planes)

def _edge(a,b):
    return tuple(sorted((a,b)))

def _chord(n,gap):
    """Exact squared unit-face chords as a+b*sqrt(5)."""
    gap=min(gap,n-gap)
    if gap==1:return Q(1),Q(0)
    if (n,gap)==(4,2):return Q(2),Q(0)
    if (n,gap)==(5,2):return Q(3,2),Q(1,2)
    if (n,gap)==(6,2):return Q(3),Q(0)
    if (n,gap)==(6,3):return Q(4),Q(0)
    raise ValueError('This exact chord implementation supports face sizes 3,4,5,6')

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

def known_chords(faces):
    distances={}
    for face in faces:
        if len(face) not in (3,4,5,6) or len(set(face))!=len(face):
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
            for v in labels:
                anchors=[a for a in face if distance(v,a) is not None]
                if len(anchors)<3:continue
                a,b,c=anchors[:3]
                aa=distance(a,b);bb=distance(a,c)
                ab=_scale(_sub(_add(aa,bb),distance(b,c)),Q(1,2))
                gram=_sub(_mul(aa,bb),_mul(ab,ab))
                assert _sign(gram)>0, 'Regular-face anchor triangle must be noncollinear'
                ra,rb,rc=[distance(v,w) for w in (a,b,c)]
                m=_scale(_add(_sub(ra,rb),aa),Q(1,2))
                n=_scale(_add(_sub(ra,rc),bb),Q(1,2))
                for x in face:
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



def _proper_contact_witness(faces,stars,vertex,given,placed):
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


def proper_contact_application(faces,stars,vertex,given,placed):
    witness=_proper_contact_witness(faces,stars,vertex,given,placed)
    return RuleApplication('proper-alternating-contact',
                           (vertex,*witness['ordered_rays']),witness=_freeze(witness))


def proper_contact_hypotheses(faces,stars,vertex,given,placed):
    """Legacy report adapter for the shared immutable contact application."""
    return proper_contact_application(faces,stars,vertex,given,placed).as_data()['witness']

def matching_vertices(distances,target,anchors,available):
    """Same exact radius profile, in the supplied deterministic vertex order."""
    profile=[distances.get(_edge(target,a)) for a in anchors]
    if any(value is None for value in profile):return []
    return [w for w in available if w not in [target,*anchors]
            and [distances.get(_edge(w,a)) for a in anchors]==profile]


def equal_distance_witnesses(distances,labels,minimum_anchors=4):
    """Input-only witnesses; properness is the caller's distinctness hypothesis."""
    for p,q in combinations(labels,2):
        anchors=[a for a in labels if a not in (p,q) and _edge(p,a) in distances
                 and distances[_edge(p,a)]==distances.get(_edge(q,a))]
        if len(anchors)>=minimum_anchors:yield p,q,anchors


def coplanarity_witnesses(distances,labels,limit=512):
    """Deterministic optional quartet consequences, with exact provenance.

    p != q and equal squared distances imply every listed anchor lies in the
    plane 2(q-p).x=|q|^2-|p|^2. Dropping consequences at the cap is harmless.
    """
    seen=set();rows=[]
    for p,q,anchors in equal_distance_witnesses(distances,labels):
        for quartet in combinations(anchors,4):
            if quartet in seen:continue
            seen.add(quartet)
            if limit is not None and len(seen)>limit:return rows,True
            rows.append(dict(distinct_vertices=[p,q],anchors=list(quartet),
                             squared_distance_profile=[_record(distances[_edge(p,a)]) for a in quartet]))
    return rows,False


def prescribed_facts(faces,strict=True):
    """Exact chord values and the first supporting face, preserving face order."""
    distances={};sources={}
    for fi,face in enumerate(faces):
        if strict and (len(face) not in (3,4,5,6) or len(set(face))!=len(face)):
            raise ValueError('Unsupported or repeated-vertex face')
        for i,j in combinations(range(len(face)),2):
            try:value=_chord(len(face),j-i)
            except ValueError:
                if strict:raise
                continue
            key=_edge(face[i],face[j])
            if key in distances and distances[key]!=value:
                raise ValueError('Conflicting prescribed chords')
            distances[key]=value;sources.setdefault(key,fi)
    return distances,sources


def reflection_hypotheses(distances,anchors,old):
    """Proof alternatives in the historical order, independent of arithmetic.

    The adapter still evaluates quantitative bounds in its own outward-rounded
    arithmetic. No numerical size threshold is used to establish a hypothesis.
    """
    rows=[];a,b,c=anchors
    if all(_edge(x,y) in distances for x,y in ((a,b),(a,c),(b,c))):
        aa,bb,cc=[distances[_edge(x,y)] for x,y in ((a,b),(a,c),(b,c))]
        ab=_scale(_sub(_add(aa,bb),cc),Q(1,2))
        gram=_sub(_mul(aa,bb),_mul(ab,ab))
        if _sign(gram)>0:
            rows.append(dict(kind='prescribed_triangle',reason='three prescribed centre sides',
                             gram_lower_bound=gram,anchors=list(anchors)))
    unit=(Q(1),Q(0));phi2=(Q(3,2),Q(1,2))
    for a,b,c in permutations(anchors):
        if (distances.get(_edge(a,b))==distances.get(_edge(b,c))==unit
                and [distances.get(_edge(old,x)) for x in (a,b,c)]==[unit,unit,phi2]):
            rows.append(dict(kind='unit_chain_phi',reason='unit centre chain and radius profile (1,1,phi^2)',
                             gram_lower_bound='sin(pi/15)^2',anchors=[a,b,c]))
            break
    profile=[distances.get(_edge(old,a)) for a in anchors]
    if None not in profile and len(set(profile))==1 and _sign(profile[0])>0:
        rows.append(dict(kind='equal_radius_distinct',
                         reason='three distinct centres equidistant from an existing vertex; no uniform bound',
                         gram_lower_bound=(Q(0),Q(0)),anchors=list(anchors)))
    return rows


def reflection_application(distances,target,old,anchors):
    """Check and package a reflection construction from exact shared facts.

    The witness may contain a symbolic lower bound; the numeric adapter
    encloses that bound with its own rigorous arithmetic before division.
    """
    proofs=reflection_hypotheses(distances,anchors,old)
    if (target==old or len(set((target,old,*anchors)))!=5 or not proofs
            or not matching_vertices(distances,target,anchors,[old])):
        raise ValueError('Unverified reflection application')
    return RuleApplication('proper-three-centre-reflection',(target,old,*anchors),
                           witness=_freeze(dict(noncollinearity=proofs)))


@lru_cache(maxsize=256)
def _facts_cached(faces):
    labels=tuple(sorted({v for f in faces for v in f}))
    prescribed,sources=prescribed_facts(faces)
    completed,proofs,contradiction=complete_distances(faces,labels,prescribed)
    quartets,limited=coplanarity_witnesses(completed,labels) if contradiction is None else ([],False)
    return dict(schema='regular-face-geometric-facts-v1',labels=labels,
                prescribed=prescribed,distances=completed,sources=sources,
                proofs=proofs,contradiction=contradiction,
                coplanarity=quartets,coplanarity_limit_reached=limited,
                applications=rule_applications(completed,labels,proofs,contradiction),
                hypotheses=dict(distance_completion='Planar regular faces and three noncollinear face anchors',
                                coplanarity='Proper embedding: distinct labels are distinct points'))


def facts(faces):
    """Shared immutable-input cache; each caller receives an independent value.

    These facts add no variables and remove no signs. Construction policy stays
    with the caller; supplemental necessary predicates can use all consequences.
    """
    return deepcopy(_facts_cached(tuple(tuple(f) for f in faces)))
