"""Quotient full labeled metrics by face relabeling and proper spatial congruence.

The caller supplies all cyclic-face automorphisms and a complete list of
fixed-label metrics modulo all Euclidean isometries, including reflection.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

ENGINE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ENGINE))
from listed_metrics import metric,scalar


def automorphisms(faces):
    """An oriented face corner and its image determine a map on the connected dual."""
    def traversal(hand, root, offset):
        dart={(a,b):(i,j) for i,f in enumerate(hand) for j,(a,b) in enumerate(zip(f,f[1:]+f[:1]))}
        queue=[(root,offset)]
        seen={root}
        labels={}
        code=[]
        for i,j in queue:
            f=hand[i]; f=f[j:]+f[:j]
            code.append(tuple(labels.setdefault(v,len(labels)) for v in f))
            for a,b in zip(f,f[1:]+f[:1]):
                other,pos=dart[b,a]
                if other not in seen:
                    seen.add(other);queue.append((other,pos))
        return code,list(labels)
    anchor=faces.index(max(faces,key=len))
    wanted,original=traversal(faces,anchor,0)
    result=[]
    for hand in (faces,[f[::-1] for f in faces]):
        for i,f in enumerate(hand):
            if len(f)!=len(faces[anchor]):continue
            for j in range(len(f)):
                code,labels=traversal(hand,i,j)
                if code==wanted:
                    mapping=dict(zip(original,labels))
                    result.append(tuple(mapping[v] for v in range(len(labels))))
    return result


def cycle(face):
    f=tuple(face)
    return min(f[i:]+f[:i] for i in range(len(f)))


def orientation(reference,cycles):
    direct={cycle(f) for f in reference}
    image={cycle(f) for f in cycles}
    if len(image)!=len(reference):raise ValueError('Repeated or missing cyclic face')
    if image==direct:return 1
    if image=={cycle(f[::-1]) for f in reference}:return -1
    raise ValueError('Faces do not match a single orientation of the input sphere')


@lru_cache(maxsize=16384)
def exact_value(text):
    from fold_exact import algebraic_value,z
    if not text.startswith('PolynomialRootIndexed('):return algebraic_value(text)
    coeff,index=scalar(text)
    if len(coeff)==2:return z.RealVal(Fraction(-coeff[0],coeff[1]))
    terms=[f'(* {a} (^ x {i}))' for i,a in enumerate(coeff) if a]
    return algebraic_value(f'(root-obj (+ {" ".join(terms)}) {index})')


def stored_orientation(faces,row):
    """Sign of the input sphere's oriented volume in this stored coordinate frame."""
    geometry=row.get('geometry',{})
    outward=geometry.get('oriented_faces')
    if outward:
        # These are the outward cycles certified by the geometry predicate
        # on this very pose (including its choice of ambient orientation).
        return orientation(faces,outward),'certified outward face cycles'

    from fold_exact import z
    def sign(x):
        x=z.simplify(x)
        if z.is_true(z.simplify(x>0)):return 1
        if z.is_true(z.simplify(x<0)):return -1
        if z.is_true(z.simplify(x==0)):return 0
        raise ValueError('Undecided algebraic orientation')
    xyz=row['coordinates_exact']
    order=row.get('vertex_order', list(range(len(xyz))))
    if len(order)!=len(xyz) or len(set(order))!=len(order):raise ValueError('Invalid coordinate labels')
    coords=dict(zip(order,xyz))
    @lru_cache(None)
    def point(i):return tuple(exact_value(x) for x in coords[i])
    def det(a,b,c):
        return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
    def sub(a,b):return tuple(x-y for x,y in zip(a,b))
    center=row.get('kernel_point_exact',geometry.get('visibility_center'))
    if center is not None:
        center=tuple(exact_value(x) for x in center)
    elif row.get('kernel_point_rational') is not None:
        center=tuple(z.RealVal(Fraction(a,b)) for a,b in row['kernel_point_rational'])
    if center is not None:
        # The kernel and proper embedding have already been established. At
        # least one facet has nonzero margin for this full-dimensional body.
        for f in faces:
            a,b,c=map(point,f[:3])
            s=sign(det(sub(b,a),sub(c,a),sub(a,center)))
            if s:return s,'exact determinant with certified kernel point'
        raise ValueError('Every face contains the stated kernel point')
    origin=point(faces[0][0]);volume=z.RealVal(0)
    for face in faces:
        a=sub(point(face[0]),origin)
        for i in range(1,len(face)-1):
            volume+=det(a,sub(point(face[i]),origin),sub(point(face[i+1]),origin))
    s=sign(volume)
    if not s:raise ValueError('The input-oriented boundary has zero volume')
    return s,'exact oriented volume'


def proper_orbits(faces,listing,permutations,representatives_only=False):
    """Return the unoriented metric orbits and their proper classes, with stored representative IDs.

    Faces must be cyclically oriented consistently. Permutations p are indices
    on normalized labels. The action is D'(i,j)=D(p[i],p[j]).
    """
    if isinstance(listing,dict):
        if listing.get('count_is_complete') is not True:raise ValueError('Incomplete source list')
        listing=listing['realizations']
    if not listing:return []
    n=len(set().union(*faces));pairs=list(combinations(range(n),2));slot={e:i for i,e in enumerate(pairs)}
    if set().union(*faces)!=set(range(n)):raise ValueError('Expected normalized vertices')
    rows={}; by_metric={}; numbers={}
    for row in listing:
        rid=row.get('id',row.get('solver_id'))
        if rid is None or rid in rows:raise ValueError('Missing or repeated solver ID')
        key=tuple(numbers.setdefault(x,len(numbers)) for x in metric(row,n))
        if key in by_metric:raise ValueError('Duplicate exact labeled metric')
        rows[rid]=row; by_metric[key]=rid

    actions=[];seen=set()
    for perm in permutations:
        p=tuple(perm[i] for i in range(n))
        if sorted(p)!=list(range(n)) or p in seen:raise ValueError('Invalid or duplicate automorphism')
        seen.add(p)
        parity=orientation(faces,[[p[i] for i in f] for f in faces])
        actions.append((tuple(slot[tuple(sorted((p[i],p[j])))] for i,j in pairs),parity))
    if tuple(range(n)) not in seen:raise ValueError('Identity automorphism is missing')
    by_id={rid:key for key,rid in by_metric.items()}
    orientations={}
    def pose_sign(rid):
        if rid not in orientations:orientations[rid]=stored_orientation(faces,rows[rid])
        return orientations[rid][0]

    result=[];remaining=set(rows);next_class=1
    while remaining:
        base=min(remaining);ref=by_id[base];images=defaultdict(list)
        for action,parity in actions:
            image=tuple(ref[i] for i in action)
            if image not in by_metric:raise ValueError('Exact labeled bank is not closed under face permutations')
            images[by_metric[image]].append(parity)
        ids=sorted(images);stab=images[base]
        if not set(ids)<=remaining or len(ids)*len(stab)!=len(actions) or any(len(h)!=len(stab) for h in images.values()):
            raise ValueError('Incomplete face-action orbit or inconsistent stabilizer')
        chiral=-1 not in stab
        if representatives_only:
            # Both hands are explicit transforms of one pose. No orientation
            # comparison between independently stored coordinate frames is needed.
            classes=[dict(class_id=next_class,representative_solver_id=base,
                          representative_pose='as stored')]
            if chiral:
                classes.append(dict(class_id=next_class+1,representative_solver_id=base,
                                    representative_pose='mirror'))
            result.append(dict(source_ids=ids,group_order=len(actions),stabilizer_order=len(stab),
                               proper_stabilizer_order=stab.count(1),improper_stabilizer_order=stab.count(-1),
                               chiral=chiral,classes=classes))
            remaining.difference_update(ids)
            next_class+=len(classes)
            continue
        stored={}
        if chiral:
            for rid,parities in images.items():
                if len(set(parities))!=1:raise ValueError('Inconsistent orientation coset')
                # Relabeling a pose multiplies its input-oriented volume sign
                # by parity. Moving that relabeled pose into the stored target
                # frame has determinant sign equal to the product below.
                hand=pose_sign(base)*parities[0]*pose_sign(rid)
                stored[rid]=next_class+(hand<0)
        else:
            stored={rid:next_class for rid in ids}
        classes=[]
        for class_id in range(next_class,next_class+1+int(chiral)):
            as_stored=[rid for rid in ids if stored[rid]==class_id]
            mirrored=[rid for rid in ids if not chiral or stored[rid]!=class_id]
            classes.append(dict(class_id=class_id,representative_solver_id=(as_stored or mirrored)[0],
                                representative_pose='as stored' if as_stored else 'mirror',
                                as_stored_source_ids=as_stored,mirrored_source_ids=mirrored))
        result.append(dict(source_ids=ids,group_order=len(actions),stabilizer_order=len(stab),
                           proper_stabilizer_order=stab.count(1),improper_stabilizer_order=stab.count(-1),
                           chiral=chiral,stored_pose_classes=stored,classes=classes))
        remaining.difference_update(ids)
        next_class+=len(classes)
    return result
