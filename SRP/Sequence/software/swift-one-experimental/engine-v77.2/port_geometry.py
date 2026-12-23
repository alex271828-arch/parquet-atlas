"""Finite local port geometry only; caller owns input, scheduling and output.

No global folding, body admissibility, field compiler or search is imported.
All returned scalars are live values of the selected exact runtime. A timeout
raises before completion: the caller must retain the pending parent operation.
"""
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from time import monotonic

SCHEMA='finite-local-port-geometry-v1'


def _hash(path):return sha256(Path(path).read_bytes()).hexdigest()
def _digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


class Exact:
    """One caller-selected runtime and its actually loaded scalar/vector code."""
    def __init__(self,runtime,*,runtime_path,runtime_binding):
        path=Path(runtime.__file__).resolve()
        if path!=Path(runtime_path).resolve()or _hash(path)!=runtime_binding.get('adapter_sha256'):
            raise ValueError('Changed selected runtime origin')
        if runtime.identity()!=runtime_binding:raise ValueError('Changed selected exact runtime')
        module=sys.modules.get(runtime.A.__module__)
        expected=Path(runtime.VENDOR)/'backend/software/srp-realizations-v0.1/algebraic.py'
        if (module is None or not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=expected.resolve()
            or runtime.A is not module.A):raise ValueError('Foreign loaded scalar implementation')
        relative=str(expected.relative_to(runtime.VENDOR))
        if runtime.source_manifest().get(relative)!=_hash(expected):raise ValueError('Changed scalar source bytes')
        for name in ('add','sub','scale','dot','cross','cosine'):
            operation=getattr(module,name)
            implementation=getattr(operation,'__wrapped__',operation)
            if implementation.__globals__.get('A')is not runtime.A:raise ValueError('Foreign exact vector operation')
            setattr(self,name,operation)
        self.A=runtime.A;self.Unresolved=runtime.Unresolved
        self.binding=dict(schema=SCHEMA,helper_sha256=_hash(__file__),runtime_path=str(path),
                          runtime=deepcopy(runtime_binding),scalar_source_sha256=_hash(expected))

    def scalar(self,value):
        if type(value)is not self.A:raise ValueError('A scalar from the selected exact runtime is required')
        return value


def _due(deadline):
    if type(deadline)not in (int,float)or not math.isfinite(deadline):raise ValueError('Finite absolute deadline required')
    if monotonic()>=deadline:raise TimeoutError('Local port geometry remains pending')


def _star(star):
    k=star['degree'];rays=star['rays'];sizes=star['corner_sizes'];ports=star['port_classes']
    if (type(k)is not int or k not in (3,4,5)or len(rays)!=k or len(set(rays))!=k
        or len(sizes)!=k or any(type(n)is not int or n<3 for n in sizes)
        or len(ports)!=k or any(type(c)is not int or c<0 for c in ports)):
        raise ValueError('Complete ordered degree3..5 star required')
    pairs={}
    for i,cid in enumerate(ports):
        pair=tuple(sorted(((i-1)%k,(i+1)%k)))
        if pair in pairs and pairs[pair]!=cid:raise ValueError('Identical ray pairs must share a port class')
        pairs[pair]=cid
    return k,pairs,sum((Fraction(n-2,n)for n in sizes),Fraction())


def _constraints(star,values,exact,deadline,complete=False):
    k,pairs,budget=_star(star)
    if complete and not set(star['port_classes'])<=set(values):raise ValueError('Full Gram needs all local port values')
    known={cid:exact.scalar(values[cid])for cid in set(star['port_classes'])&set(values)}
    dots={};conflict=False
    def put(pair,value):
        nonlocal conflict
        if pair in dots and dots[pair]!=value:conflict=True
        dots[pair]=value
    for i,n in enumerate(star['corner_sizes']):
        _due(deadline);put(tuple(sorted((i,(i+1)%k))),-exact.cosine(2,n))
    for pair,cid in pairs.items():
        if cid in known:put(pair,known[cid])
    return k,pairs,budget,known,dots,conflict


def _validate_order(k,star,known,dots,order):
    count=1 if k==4 else 2;positions=order['selected_positions'];anchor=order['anchor_pair']
    if (len(positions)!=count or len(set(positions))!=count
        or any(type(i)is not int or not 0<=i<k or star['port_classes'][i]not in known for i in positions)):
        raise ValueError('Insufficient distinct known port positions')
    diagonals=[list(sorted(((i-1)%k,(i+1)%k)))for i in positions]
    if order['selected_diagonals']!=diagonals:raise ValueError('Changed selected diagonal association')
    if (len(anchor)!=2 or type(anchor[0])is not int or not 0<=anchor[0]<k
        or anchor[1]!=(anchor[0]+1)%k):raise ValueError('Fixed adjacent initial rays required')
    reached=set(anchor);steps=order['steps']
    if len(steps)!=k-2 or order['raw_ray_branch_exponent']!=len(steps):raise ValueError('Incomplete finite ray order')
    for step in steps:
        vertex=step['ray'];a=step['anchors']
        if (type(vertex)is not int or not 0<=vertex<k or vertex in reached
            or len(a)!=2 or len(set(a))!=2 or not set(a)<=reached
            or any(tuple(sorted((vertex,v)))not in dots for v in a)):
            raise ValueError('Ray step lacks two prescribed known dot products')
        reached.add(vertex)
    if reached!=set(range(k)):raise ValueError('Ray order lost a label')


def _base(k,anchor,dots,exact):
    A=exact.A;c=dots[tuple(sorted(anchor))];s2=1-c*c
    if s2.sign()<=0:raise ValueError('Original face angle must have a positive sine')
    return {anchor[0]:(A(1),A(),A()),anchor[1]:(c,s2.sqrt(),A())}


def _finish(star,rays,known,dots,exact,deadline):
    k=star['degree'];A=exact.A
    for i in range(k):
        _due(deadline)
        if exact.dot(rays[i],rays[i])!=1:return None,'nonunit_ray'
    gram=tuple(tuple(exact.dot(rays[i],rays[j])for j in range(k))for i in range(k))
    for pair,value in dots.items():
        if gram[pair[0]][pair[1]]!=value:return None,'known_dot_mismatch'
    if any(gram[i][j]==1 for i in range(k)for j in range(i)):
        return None,'coincident_distinct_unit_neighbors'
    values={}
    for i,cid in enumerate(star['port_classes']):
        value=gram[(i-1)%k][(i+1)%k]
        if cid in values and values[cid]!=value:return None,'port_alias_mismatch'
        if cid in known and known[cid]!=value:return None,'known_port_mismatch'
        values[cid]=value
    _due(deadline)
    return dict(port_values=values,new_port_values={c:v for c,v in values.items()if c not in known},
                gram=gram,rays=tuple(rays[i]for i in range(k))),None


def local_port_children(star,known_ports,order,*,exact,deadline):
    """All signed local ray children and JOINT port tuples; no O(3) quotient.

    Only a checked strict-angle-budget degree4/5 star uses the singular-anchor
    exclusion. Other domains raise Unresolved; they are not classified empty.
    """
    _due(deadline);k,pairs,budget,known,dots,conflict=_constraints(star,known_ports,exact,deadline)
    if k not in (4,5)or budget>=2:raise exact.Unresolved('Finite propagation requires degree4/5 and strict angle budget')
    _validate_order(k,star,known,dots,order)
    result=dict(schema=SCHEMA,kind='local_port_children',binding=deepcopy(exact.binding),
        star_sha256=_digest(star),order=deepcopy(order),angle_sum_over_pi=[budget.numerator,budget.denominator],
        known_port_values=dict(known),children=[],exclusions=[],complete=False,quotient='none_all_signed_coordinate_children')
    if conflict:
        result['exclusions'].append(dict(reason='conflicting_prescribed_dot'));result['complete']=True;_due(deadline);return result
    frontier=[(_base(k,order['anchor_pair'],dots,exact),[])]
    for index,step in enumerate(order['steps']):
        next_frontier=[]
        for rays,word in frontier:
            _due(deadline);a,b=step['anchors'];v=step['ray'];u,w=rays[a],rays[b]
            c=exact.dot(u,w);D=1-c*c
            if D.sign()<=0:
                # Every completed admissible star has all ray pairs independent:
                # +1 contradicts unit-neighbor injectivity, -1 the strict budget.
                reason='coincident_anchors'if c==1 else'antipodal_anchors'if c==-1 else'invalid_anchor_gram'
                result['exclusions'].append(dict(step=index,word=word,reason=reason,
                    guard='strict_angle_budget_and_distinct_unit_neighbors'));continue
            p=dots[tuple(sorted((v,a)))];q=dots[tuple(sorted((v,b)))];height=D-p*p+2*c*p*q-q*q
            sign=height.sign()
            if sign<0:
                result['exclusions'].append(dict(step=index,word=word,reason='negative_height_squared'));continue
            _due(deadline);root=height.sqrt();normal=exact.cross(u,w)
            center=exact.add(exact.scale(u,p-c*q),exact.scale(w,q-c*p))
            for hand in ((0,)if sign==0 else(-1,1)):
                _due(deadline);point=exact.scale(exact.add(center,exact.scale(normal,root*hand)),1/D)
                child=dict(rays);child[v]=point
                record=dict(ray=v,anchors=list(step['anchors']),height_sign=hand,
                            covered_sign_slots=[-1,1]if hand==0 else[hand])
                next_frontier.append((child,word+[record]))
        frontier=next_frontier
    for rays,word in frontier:
        _due(deadline);child,reason=_finish(star,rays,known,dots,exact,deadline)
        if reason:result['exclusions'].append(dict(word=word,reason=reason))
        else:child['word']=word;result['children'].append(child)
    _due(deadline);result['complete']=True;return result


def full_star_hand(star,ports,*,exact,deadline):
    """Factor a complete Gram: one positive pivot height, then its mirror.

    Rank2 is retained with one proper hand. No strict-curvature hypothesis is
    needed here: the fixed adjacent pair has a positive CONSTANT determinant.
    """
    _due(deadline);k,pairs,budget,known,dots,conflict=_constraints(star,ports,exact,deadline,complete=True)
    result=dict(schema=SCHEMA,kind='full_star_hand',binding=deepcopy(exact.binding),star_sha256=_digest(star),
                known_port_values=dict(known),hands=[],rank=None,proper_hand_count=0,reason=None,complete=False)
    if conflict:result.update(reason='conflicting_prescribed_dot',complete=True);_due(deadline);return result
    if len(dots)!=k*(k-1)//2:raise ValueError('Complete local Gram is not represented')
    A=exact.A;gram=tuple(tuple(A(1)if i==j else dots[tuple(sorted((i,j)))]for j in range(k))for i in range(k))
    c=gram[0][1];s2=1-c*c
    if s2.sign()<=0:raise ValueError('Original adjacent angle has no positive sine')
    s=s2.sqrt();xy=[];heights=[]
    for j in range(k):
        _due(deadline);x=gram[0][j];y=(gram[1][j]-c*x)/s;h=1-x*x-y*y
        if h.sign()<0:result.update(reason='negative_pivot_height',complete=True);_due(deadline);return result
        xy.append((x,y));heights.append(h)
    pivot=next((j for j,h in enumerate(heights)if h.sign()>0),None)
    if pivot is None:z=[A()for _ in range(k)]
    else:
        _due(deadline);zp=heights[pivot].sqrt();xp,yp=xy[pivot]
        z=[(gram[pivot][j]-xp*x-yp*y)/zp for j,(x,y)in enumerate(xy)]
    rays={j:(x,y,z[j])for j,(x,y)in enumerate(xy)}
    child,reason=_finish(star,rays,known,dots,exact,deadline)
    if reason:result.update(reason=reason,complete=True);_due(deadline);return result
    result.update(rank=2 if pivot is None else 3,pivot=pivot,gram=gram,port_values=child['port_values'])
    result['hands']=[child['rays']]
    if pivot is not None:result['hands'].append(tuple((x,y,-z)for x,y,z in child['rays']))
    _due(deadline);result.update(proper_hand_count=len(result['hands']),complete=True);return result
