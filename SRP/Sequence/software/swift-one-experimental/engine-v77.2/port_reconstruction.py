"""All proper face-pose lifts of one fixed complete port tuple on a sphere.

No body classifier, field compiler or port solver. Returned values are LIVE
selected-runtime scalars. Timeout leaves the caller's fixed-port parent pending.
"""
from collections import defaultdict,deque
from copy import deepcopy
from itertools import product
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
for name in ('port_geometry','port_incidence'):
    module=sys.modules.get(name)
    if module is not None and Path(getattr(module,'__file__','')).resolve()!=HERE/(name+'.py'):
        raise ImportError('A foreign local port helper is loaded: '+name)
import port_geometry as G
import port_incidence as P

SCHEMA='finite-fixed-port-face-poses-v1'
Exact=G.Exact


def identity(exact):
    A=exact.A
    return (tuple(tuple(A(int(i==j))for j in range(3))for i in range(3)),(A(),A(),A()))


def _mv(matrix,vector,exact):
    return tuple(sum((a*b for a,b in zip(row,vector)),exact.A())for row in matrix)


def _mm(left,right,exact):
    columns=tuple(zip(*right))
    return tuple(tuple(sum((a*b for a,b in zip(row,column)),exact.A())for column in columns)for row in left)


def apply(pose,point,*,exact):return exact.add(_mv(pose[0],point,exact),pose[1])


def compose(left,right,*,exact):
    return (_mm(left[0],right[0],exact),exact.add(_mv(left[0],right[1],exact),left[1]))


def inverse(pose,*,exact):
    rotation=tuple(zip(*pose[0]))
    return (rotation,exact.scale(_mv(rotation,pose[1],exact),-1))


def reflected(pose):
    """Sbar H Sbar, including its translation; no sine division."""
    signs=(1,1,-1)
    return (tuple(tuple(signs[i]*signs[j]*pose[0][i][j]for j in range(3))for i in range(3)),
            tuple(signs[i]*pose[1][i]for i in range(3)))


def same(left,right):
    return left[0]==right[0]and left[1]==right[1]


def polygon(n,*,exact,deadline):
    """Unit regular reference polygon in z=0, with fixed positive sine."""
    G._due(deadline);A=exact.A;c=exact.cosine(2,n);s2=1-c*c
    if s2.sign()<=0:raise ValueError('Ordinary regular polygon needs a positive sine')
    s=s2.sqrt();point=(A(),A(),A());direction=(A(1),A(),A());points=[]
    for _ in range(n):
        G._due(deadline);points.append(point);point=exact.add(point,direction)
        x,y,z=direction;direction=(c*x-s*y,s*x+c*y,z)
    if point!=(A(),A(),A())or direction!=(A(1),A(),A()):raise ValueError('Reference polygon failed exact closure')
    return tuple(points)


def face_pose(face,vertex,rays,reference,*,exact,deadline):
    """Unique SE3 map of the reference face into this vertex-centred star."""
    G._due(deadline);i=face.index(vertex);point=reference[i]
    u=exact.sub(reference[(i+1)%len(face)],point);w=exact.sub(reference[i-1],point)
    U=rays[face[(i+1)%len(face)]];W=rays[face[i-1]]
    c=exact.dot(u,w);s2=1-c*c
    if s2.sign()<=0:raise ValueError('Face corner must have a positive fixed sine')
    s=s2.sqrt();v=exact.scale(exact.sub(w,exact.scale(u,c)),1/s)
    V=exact.scale(exact.sub(W,exact.scale(U,c)),1/s)
    source=tuple(zip(u,v,exact.cross(u,v)));target=tuple(zip(U,V,exact.cross(U,V)))
    rotation=_mm(target,tuple(zip(*source)),exact)
    return (rotation,exact.scale(_mv(rotation,point,exact),-1))


def parity_choices(vertices,edges,*,deadline):
    """All bit choices for the checked nonflat XOR graph, including components."""
    G._due(deadline);vertices=set(vertices);adj=defaultdict(list)
    for row in edges:
        a,b=row['vertices'];delta=row['parity']
        if a not in vertices or b not in vertices or a==b or type(delta)is not int or delta not in (0,1):
            raise ValueError('Malformed nonflat parity edge')
        adj[a].append((b,delta,row['edge']));adj[b].append((a,delta,row['edge']))
    offsets={};components=[]
    for root in sorted(vertices):
        if root in offsets:continue
        todo=deque([root]);offsets[root]=0;component=[]
        while todo:
            G._due(deadline);v=todo.popleft();component.append(v)
            for w,delta,edge in adj[v]:
                wanted=offsets[v]^delta
                if w in offsets:
                    if offsets[w]!=wanted:
                        return dict(consistent=False,reason='nonflat_parity_cycle',edge=edge,components=components,offsets=offsets)
                else:offsets[w]=wanted;todo.append(w)
        components.append(sorted(component))
    return dict(consistent=True,components=components,offsets=offsets,
                assignment_count=2**len(components))


def hand_assignments(parity,vertices,*,deadline):
    """Every component flip; other (rank2) vertices have their sole hand."""
    if not parity['consistent']:raise ValueError('Consistent parity cover required')
    for bits in product((0,1),repeat=len(parity['components'])):
        G._due(deadline);hands={v:0 for v in vertices}
        for bit,component in zip(bits,parity['components']):
            for v in component:hands[v]=bit^parity['offsets'][v]
        yield list(bits),hands


def _checked(faces,quotient,values,exact,deadline):
    G._due(deadline)
    if type(exact)is not Exact or exact.binding['helper_sha256']!=G._hash(G.__file__):
        raise ValueError('Selected reviewed local geometry required')
    if not isinstance(faces,list)or not faces:raise ValueError('A nonempty checked face list is required')
    directed=defaultdict(list)
    for fi,face in enumerate(faces):
        if not isinstance(face,list)or len(face)<3 or len(set(face))!=len(face):raise ValueError('Simple ordinary face required')
        for a,b in zip(face,face[1:]+face[:1]):directed[tuple(sorted((a,b)))].append((fi,a,b))
    if any(len(rows)!=2 or rows[0][1:]!=rows[1][1:][::-1]for rows in directed.values()):
        raise ValueError('Two coherent oriented face uses per edge required')
    actual=P.quotient(faces)
    if actual!=quotient:raise ValueError('Changed ordered-star/edge-port quotient')
    labels=set().union(*map(set,faces))
    if len(labels)-len(directed)+len(faces)!=2:raise ValueError('Spherical Euler characteristic required')
    adjacent=defaultdict(set)
    for rows in directed.values():a,b=rows[0][0],rows[1][0];adjacent[a].add(b);adjacent[b].add(a)
    todo=[0];seen=set()
    while todo:
        v=todo.pop()
        if v not in seen:seen.add(v);todo.extend(adjacent[v]-seen)
    if len(seen)!=len(faces):raise ValueError('Connected face-dual graph required')
    if any(s['degree']not in (3,4,5)for s in quotient['stars']):
        raise exact.Unresolved('Complete fixed-port reconstruction requires degree3..5')
    if set(values)!={row['id']for row in quotient['classes']}:
        raise ValueError('Exactly the full fixed port tuple is required')
    for value in values.values():exact.scalar(value)
    G._due(deadline)


def reconstruct(faces,quotient,port_values,*,exact,deadline,base_face=0):
    """Exhaust all proper face-map lifts of ONE fixed port tuple.

    Local coincident unit neighbors are excluded by the reviewed necessary
    properness rule. Other body admissibility and closed-kernel checks are NOT
    performed. Every compatible component hand is retained, including mirrors.
    """
    _checked(faces,quotient,port_values,exact,deadline)
    if type(base_face)is not int or not 0<=base_face<len(faces):raise ValueError('Valid fixed base face required')
    result=dict(schema=SCHEMA,binding=dict(exact=deepcopy(exact.binding),
        sources={n:G._hash(HERE/n)for n in ('port_reconstruction.py','port_geometry.py','port_incidence.py')}),
        faces_sha256=G._digest(faces),quotient_sha256=G._digest(quotient),known_port_values=dict(port_values),
        base_face=base_face,local_stars=[],edge_transitions=[],parity=None,placements=[],exclusions=[],
        complete=False,geometry_complete=False,realization_counts=None,
        quotient='none_all_proper_component_hands',active_operation='local_grams')
    def excluded(reason,**metadata):
        result['exclusions'].append(dict(reason=reason,**metadata));G._due(deadline)
        result.update(complete=True,active_operation=None);return result
    references={n:polygon(n,exact=exact,deadline=deadline)for n in sorted(set(map(len,faces)))}
    local={};poses={};rank3=set()
    for star in quotient['stars']:
        G._due(deadline);v=star['vertex'];hand=G.full_star_hand(star,port_values,exact=exact,deadline=deadline)
        result['local_stars'].append(dict(vertex=v,rank=hand['rank'],proper_hand_count=hand['proper_hand_count'],
                                         star_sha256=hand['star_sha256'],reason=hand['reason']))
        if not hand['hands']:return excluded('invalid_local_gram',vertex=v,local_reason=hand['reason'])
        local[v]=hand
        if hand['rank']==3:rank3.add(v)
        rays=dict(zip(star['rays'],hand['hands'][0]));poses[v]={}
        for fi in star['corner_faces']:
            poses[v][fi]=face_pose(faces[fi],v,rays,references[len(faces[fi])],exact=exact,deadline=deadline)
    result['active_operation']='edge_parity';nonflat=[]
    for edge in quotient['edges']:
        G._due(deadline);a,b=edge['vertices'];f,g=sorted(edge['faces'])
        left=compose(inverse(poses[a][f],exact=exact),poses[a][g],exact=exact)
        right=compose(inverse(poses[b][f],exact=exact),poses[b][g],exact=exact)
        flat=same(left,reflected(left));right_flat=same(right,reflected(right))
        if flat!=right_flat:return excluded('endpoint_flat_stratum_mismatch',edge=edge['id'],left=left,right=right)
        if flat:
            if not same(left,right):return excluded('flat_edge_transform_mismatch',edge=edge['id'],left=left,right=right)
            parity=None
        else:
            if a not in rank3 or b not in rank3:return excluded('nonflat_rank_two_endpoint',edge=edge['id'])
            if same(left,right):parity=0
            elif same(left,reflected(right)):parity=1
            else:return excluded('signed_edge_transform_mismatch',edge=edge['id'],left=left,right=right)
            nonflat.append(dict(edge=edge['id'],vertices=[a,b],parity=parity))
        result['edge_transitions'].append(dict(edge=edge['id'],vertices=[a,b],faces=[f,g],
                                              flat=flat,parity=parity,reference_transform=left))
    if rank3-set(v for e in nonflat for v in e['vertices']):
        raise ValueError('Rank3 star unexpectedly has only flat incident edges')
    parity=parity_choices(rank3,nonflat,deadline=deadline);result['parity']=parity
    if not parity['consistent']:return excluded(parity['reason'],edge=parity['edge'])
    result['active_operation']='face_pose_lifts'
    for bits,hands in hand_assignments(parity,local,deadline=deadline):
        graph=defaultdict(list)
        for row in result['edge_transitions']:
            G._due(deadline);a,b=row['vertices'];f,g=row['faces']
            transition=reflected(row['reference_transform'])if hands[a]else row['reference_transform']
            graph[f].append((g,transition,row['edge']));graph[g].append((f,inverse(transition,exact=exact),row['edge']))
        face_poses={base_face:identity(exact)};todo=deque([base_face]);failure=None
        while todo and failure is None:
            f=todo.popleft()
            for g,transition,eid in graph[f]:
                G._due(deadline);candidate=compose(face_poses[f],transition,exact=exact)
                if g in face_poses:
                    if not same(face_poses[g],candidate):
                        failure=dict(reason='full_SE3_dual_holonomy',edge=eid,faces=[f,g],
                                     expected_pose=face_poses[g],derived_pose=candidate);break
                else:face_poses[g]=candidate;todo.append(g)
        if failure is not None:
            result['exclusions'].append(dict(failure,component_bits=list(bits)));continue
        if len(face_poses)!=len(faces):raise ValueError('Incomplete connected dual traversal')
        points={}
        for fi,face in enumerate(faces):
            for label,point in zip(face,references[len(face)]):
                G._due(deadline);value=apply(face_poses[fi],point,exact=exact)
                if label in points and points[label]!=value:
                    failure=dict(reason='label_occurrence_mismatch',face=fi,vertex=label);break
                points[label]=value
            if failure is not None:break
        if failure is not None:result['exclusions'].append(dict(failure,component_bits=list(bits)));continue
        result['placements'].append(dict(component_bits=list(bits),star_hands=hands,
            face_poses=[face_poses[i]for i in range(len(faces))],points=points,
            scope='Exact labeled regular-face map only; full properness/CLOSED-kernel/public equivalence remain'))
    if len(result['placements'])+len(result['exclusions'])!=parity['assignment_count']:
        raise ValueError('Lost a compatible component-hand assignment')
    G._due(deadline);result.update(complete=True,active_operation=None);return result
