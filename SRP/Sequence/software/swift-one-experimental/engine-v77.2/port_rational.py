"""Matched degree-four local port rules; no global realization classification.

The caller supplies checked normalized star/quotient incidence and one selected
exact arithmetic adapter. Local O(3) tuples require later ALL-proper-hand and
full-SE(3) reconstruction. An interrupted call returns no completed child cover.
"""
from collections import deque
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
from time import monotonic

SCHEMA='rational-four-port-v1'


def _digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def _due(deadline):
    if type(deadline)not in(int,float)or not math.isfinite(deadline):
        raise ValueError('Finite absolute deadline required')
    if monotonic()>=deadline:raise TimeoutError('Port parent remains pending')


def _star(star):
    sizes=star['corner_sizes'];rays=star['rays'];ports=star['port_classes']
    if (type(star['degree'])is not int or star['degree']!=4 or len(sizes)!=4
        or any(type(n)is not int or n<3 for n in sizes)
        or len(rays)!=4 or len(set(rays))!=4 or len(ports)!=4
        or any(type(c)is not int or c<0 for c in ports)
        or ports[0]!=ports[2]or ports[1]!=ports[3]):
        raise ValueError('Complete ordered degree-four quotient star required')
    return sum((Fraction(n-2,n)for n in sizes),Fraction())


def rational_children(star,known_ports,known_position,*,exact,deadline):
    """Exhaust the qualified local O(3) joint port tuples without height roots.

    Unsupported angle patterns/angle budgets raise exact.Unresolved. Values are
    live selected exact scalars. Rejected sign slots and coalesced zero heights
    remain recorded. Global proper hands are NOT quotiented by this operation.
    """
    _due(deadline);budget=_star(star)
    if budget>=2:raise exact.Unresolved('Strict angle budget required for singular exclusion')
    if type(known_position)is not int or not 0<=known_position<4:
        raise ValueError('Known diagonal position required')
    ports=star['port_classes'];cid=ports[known_position];other=ports[(known_position+1)%4]
    if cid not in known_ports:raise ValueError('Selected diagonal is not known')
    known={c:exact.scalar(known_ports[c])for c in set(ports)&set(known_ports)}
    start=(known_position-1)%4;sizes=[star['corner_sizes'][(start+i)%4]for i in range(4)]
    if (sizes[3],sizes[2])==(sizes[0],sizes[1]):kind='identical'
    elif (sizes[3],sizes[2])==(sizes[1],sizes[0]):kind='swapped'
    else:raise exact.Unresolved('Opposite regular-angle constraint pairs do not match')
    result=dict(schema=SCHEMA,kind='rational_local_O3_cover',helper_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        arithmetic_binding=deepcopy(exact.binding),star_sha256=_digest(star),known_port_values=known,
        hypothesis=dict(known_position=known_position,rotation=start,matching=kind,
                        angle_sum_over_pi=[budget.numerator,budget.denominator]),
        children=[],exclusions=[],complete_local_port_cover=False,classification_complete=False,
        realization_count=None,proper_hand_reconstruction_required=True)
    def finish():
        _due(deadline);result['complete_local_port_cover']=True;return result
    x=known[cid];D=1-x*x;_due(deadline)
    if D.sign()<=0:
        result['exclusions'].append(dict(reason='singular_or_invalid_anchor_gram',
            guard='unit_neighbors_distinct_and_strict_angle_budget'))
        return finish()
    _due(deadline);p=-exact.cosine(2,sizes[0]);_due(deadline);q=-exact.cosine(2,sizes[1])
    H=D-p*p-q*q+2*x*p*q;_due(deadline);height_sign=H.sign()
    result['hypothesis']['height_sign']=height_sign
    if height_sign<0:
        result['exclusions'].append(dict(reason='negative_height_squared'));return finish()
    if kind=='identical'and height_sign==0:
        result['exclusions'].append(dict(reason='coincident_other_neighbors_at_zero_height'));return finish()
    if kind=='identical':
        branches=[('opposite',1-2*H/D,[[-1,1],[1,-1]])]
        result['exclusions'].append(dict(reason='coincident_other_neighbors',sign_slots=[[-1,-1],[1,1]]))
    else:
        difference=p-q;total=p+q
        branches=[('same',1-difference*difference/(1-x),[[-1,-1],[1,1]]),
                  ('opposite',-1+total*total/(1+x),[[-1,1],[1,-1]])]
    for branch,y,slots in branches:
        _due(deadline)
        reason=('coincident_other_neighbors'if y==1 else
                'known_or_aliased_port_mismatch'if other in known and known[other]!=y else None)
        if reason:
            result['exclusions'].append(dict(reason=reason,branch=branch,sign_slots=slots));continue
        values=dict(known);values[other]=y
        child=next((row for row in result['children']if row['port_values']==values),None)
        if child is None:
            child=dict(port_values=values,new_port_values={c:v for c,v in values.items()if c not in known},
                rank=2 if height_sign==0 else 3,branches=[],sign_slots=[])
            result['children'].append(child)
        child['branches'].append(branch);child['sign_slots'].extend(slots)
    return finish()


def triangle_pin_plan(quotient,*,deadline):
    """Pure incidence plan for y=-x/(1+x), retaining honest odd-walk evidence.

    The quotient must come from a checked normalized face list. This operation
    preserves input pins as data; it neither checks their joint metric values
    nor declares a bipartite component finite or empty. Unrepresented classes
    and every nontriangle star remain for the caller's full search.
    """
    _due(deadline)
    if quotient.get('schema')!='necessary-edge-port-incidence-v1':raise ValueError('Checked port quotient required')
    classes=quotient['classes'];stars=quotient['stars'];ids=[r['id']for r in classes]
    if (any(type(c)is not int or c<0 for c in ids)or len(set(ids))!=len(ids)
        or any(not isinstance(r['pin_sources'],list)or not isinstance(r['pin_face_sizes'],list)for r in classes)):
        raise ValueError('Distinct quotient classes and retained input pin records required')
    all_ids=set(ids);factors=[];adjacency={};input_pins=[]
    for row in classes:
        if row['pin_sources']:
            input_pins.append(dict(class_id=row['id'],pin_sources=deepcopy(row['pin_sources']),
                                   pin_face_sizes=deepcopy(row['pin_face_sizes'])))
    pinned={r['class_id']for r in input_pins}
    for index,star in enumerate(stars):
        _due(deadline)
        if star['degree']!=4:continue
        _star(star)
        if not set(star['port_classes'])<=all_ids:raise ValueError('Star class outside quotient')
        if star['corner_sizes']!=[3,3,3,3]:continue
        a,b=star['port_classes'][1],star['port_classes'][0];eid=len(factors)
        factors.append(dict(id=eid,star_index=index,star_sha256=_digest(star),vertex=star['vertex'],
                            x=a,y=b,relation='(1+x)*(1+y)=1'))
        adjacency.setdefault(a,[]).append((b,eid));adjacency.setdefault(b,[]).append((a,eid))
    colors={};parents={};components=[];derived=[];free=[]
    def path(vertex):
        vertices=[vertex];edges=[]
        while parents[vertex]is not None:
            _due(deadline)
            vertex,eid=parents[vertex];vertices.append(vertex);edges.append(eid)
        return list(reversed(vertices)),list(reversed(edges))
    for root in sorted(adjacency):
        if root in colors:continue
        _due(deadline);colors[root]=0;parents[root]=None;todo=deque([root]);members=[];edge_ids=set();odd=None
        while todo:
            _due(deadline);a=todo.popleft();members.append(a)
            for b,eid in adjacency[a]:
                edge_ids.add(eid)
                if b not in colors:colors[b]=colors[a]^1;parents[b]=(a,eid);todo.append(b)
                elif colors[b]==colors[a]and odd is None:
                    va,ea=path(a);vb,eb=path(b)
                    odd=dict(classes=va+[b]+list(reversed(vb[:-1])),factor_ids=ea+[eid]+list(reversed(eb)))
                    if len(odd['factor_ids'])%2!=1:raise AssertionError('Odd closed-walk construction failed')
        members.sort();component_id=len(components);pin_classes=sorted(set(members)&pinned)
        forest=[dict(class_id=v,parent=None if parents[v]is None else parents[v][0],
                     factor_id=None if parents[v]is None else parents[v][1],parity=colors[v])for v in members]
        row=dict(id=component_id,root_class=root,classes=members,factors=sorted(edge_ids),forest=forest,
                 input_pinned_classes=pin_classes,odd_closed_walk=odd,
                 domain='forced_zero'if odd else'input_pin_constraints'if pin_classes else'one_free_parameter')
        if odd:
            witness=_digest(odd)
            for v in members:
                _due(deadline)
                vertices,edges=path(v)
                derived.append(dict(class_id=v,value='0',source=dict(kind='triangle_degree4_odd_closed_walk',
                    component_id=component_id,odd_closed_walk_sha256=witness,
                    propagation_classes=vertices,propagation_factors=edges)))
        else:
            row['port_expressions']=[dict(class_id=v,root_class=root,expression='t'if colors[v]==0 else'-t/(1+t)')for v in members]
            if not pin_classes:free.append(dict(component_id=component_id,root_class=root,open_interval=['-1/2','1']))
        components.append(row)
    _due(deadline)
    return dict(schema=SCHEMA,kind='triangle_odd_cycle_pin_plan',helper_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        quotient_sha256=_digest(quotient),factors=factors,components=components,input_pins=input_pins,
        derived_pins=derived,free_parameters=free,untouched_classes=sorted(all_ids-set(adjacency)),
        complete_incidence_plan=True,classification_complete=False,realization_count=None,
        obligations=['Check all input and derived pins jointly','Retain every other star constraint',
                     'Restore every proper star hand and full SE3 assignment','Check full properness and closed kernel'])
