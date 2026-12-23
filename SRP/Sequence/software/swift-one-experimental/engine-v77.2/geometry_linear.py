"""Verified rational separators and closed-kernel witnesses without Z3 arithmetic.

Linear programs propose rational witnesses only. Outward Arb intervals verify
strict separators. Kernel boundary equalities use exact FLINT signs when needed.
An unsuccessful proposal is inconclusive and leaves the inherited exact predicate
available. Input topology and exact regular-face metrics are checked first.
"""
from fractions import Fraction
from itertools import combinations
from time import monotonic
import numpy as np
from scipy.optimize import linprog
from flint import arb,ctx,fmpq
import runtime
import interval_pruning as ip


def _rational(x):
    a,b=float(x).as_integer_ratio()
    return Fraction(a,b)


def _ball(q):return arb(fmpq(q.numerator,q.denominator))
def _row_neg(row):return tuple(-x for x in row)
def _exact_dot(a,b):return sum((x*y for x,y in zip(a,b)),runtime.A())
def _exact_sub(a,b):return tuple(x-y for x,y in zip(a,b))
def _exact_cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def _separator(rows):
    """Propose a strict homogeneous separator and verify every inequality."""
    matrix=np.asarray([[float(x.mid()) for x in row] for row in rows],dtype=float)
    norms=np.max(np.abs(matrix),axis=1)
    if not np.isfinite(matrix).all() or np.any(norms==0):return None
    proposal=linprog(np.zeros(matrix.shape[1]),A_ub=-matrix/norms[:,None],
                     b_ub=-np.ones(len(rows)),bounds=(None,None),method='highs')
    if not proposal.success:return None
    rationals=[_rational(x) for x in proposal.x]; x=list(map(_ball,rationals))
    margins=[sum((a*b for a,b in zip(row,x)),arb(0)) for row in rows]
    if not all(m>0 for m in margins):return None
    return dict(vector=[[q.numerator,q.denominator] for q in rationals],margins=list(map(str,margins)))


def _solve_exact(matrix,rhs):
    a=[list(row)+[value] for row,value in zip(matrix,rhs)]
    for j in range(len(a)):
        pivot=next((i for i in range(j,len(a)) if a[i][j].sign()!=0),None)
        if pivot is None:return None
        a[j],a[pivot]=a[pivot],a[j];pivot=a[j][j]
        a[j]=[x/pivot for x in a[j]]
        for i in range(len(a)):
            if i==j or a[i][j].sign()==0:continue
            value=a[i][j];a[i]=[x-value*y for x,y in zip(a[i],a[j])]
    return [row[-1] for row in a]


def _kernel_obstruction(faces,points,matrix,rhs,norms):
    """An exact Farkas certificate proposed by a numerical support of <=4 rows."""
    dual=linprog(rhs/norms,A_eq=np.vstack((matrix.T/norms,np.ones(len(faces)))),
                 b_eq=[0,0,0,1],bounds=(0,None),method='highs')
    if not dual.success or dual.fun>=0:return None
    support=list(map(int,np.flatnonzero(dual.x>1e-9)))
    if not 1<=len(support)<=4:return None
    columns=[];offsets=[]
    for i in support:
        a,b,c=(points[v] for v in faces[i][:3])
        n=_exact_cross(_exact_sub(b,a),_exact_sub(c,a))
        columns.append((*n,runtime.A(1)));offsets.append(_exact_dot(n,a))
    gram=[[_exact_dot(a,b) for b in columns] for a in columns]
    weights=_solve_exact(gram,[runtime.A(1)]*len(support))
    if weights is None or any(w.sign()<0 for w in weights):return None
    residual=[_exact_dot(weights,axis)-runtime.A(j==3) for j,axis in enumerate(zip(*columns))]
    if any(r.sign()!=0 for r in residual):return None
    bound=_exact_dot(weights,offsets)
    if bound.sign()>=0:return None
    return dict(excluded=True,reason='Exact nonnegative face weights prove empty closed kernel',
                face_indices=support,oriented_faces=faces,weights=[w.text() for w in weights],
                weighted_normal=['0','0','0'],weight_sum='1',weighted_offset=bound.text())


def exclude_partial_kernel(faces,points,seconds=.5,precision=192):
    """Exclude a partial placement only if BOTH kernel orientations fail.

    Orient the entire input surface before selecting its completed faces. An
    admissible completion has one of these two global orientations, and its
    closed kernel must obey every completed face halfspace. Exact nonnegative
    Farkas weights for each orientation therefore exclude every completion.
    A surviving orientation, boundary equality or failed proposal is a miss.
    """
    deadline=monotonic()+seconds
    if seconds<=0:return None
    labels,oriented=runtime.normalize(faces)
    oriented=[[labels[v] for v in f] for f in oriented]
    indices=[i for i,f in enumerate(oriented) if set(f)<=points.keys()]
    if len(indices)<2:return None
    completed=[oriented[i] for i in indices]
    with ctx.workprec(precision):
        boxes=ip.boxes(points)
        normals=[ip.cross(ip.sub(boxes[f[1]],boxes[f[0]]),
                          ip.sub(boxes[f[2]],boxes[f[0]])) for f in completed]
        matrix=np.asarray([[float(x.mid()) for x in n] for n in normals])
        rhs=np.asarray([float(ip.dot(n,boxes[f[0]]).mid()) for n,f in zip(normals,completed)])
        norms=np.max(np.abs(matrix),axis=1)
        if not np.isfinite(matrix).all() or not np.isfinite(rhs).all() or np.any(norms==0):return None
        supports=[]
        for sign in (1,-1):
            if monotonic()>=deadline:return None
            fs=completed if sign==1 else [f[::-1] for f in completed]
            obstruction=_kernel_obstruction(fs,points,sign*matrix,sign*rhs,norms)
            if obstruction is None:return None
            # Keep only concise branch accounting. Exact weights were checked
            # above; detailed certificate recording is not part of normal work.
            supports.append([indices[i] for i in obstruction['face_indices']])
    return dict(reason='completed faces exclude both closed-kernel orientations',
                face_supports=supports)


def certify_geometry(faces,points,seconds=5,precision=192):
    start=monotonic();deadline=start+seconds
    if seconds<=0 or precision<32:raise ValueError('Positive geometry work allowance required')
    if set(points)!=set(v for f in faces for v in f):return dict(certified=False,reason='Incomplete point placement')
    try:runtime._check(faces,points)
    except runtime.Excluded as error:return dict(certified=False,excluded=True,reason=str(error))
    labels,oriented=runtime.normalize(faces)
    faces=[[labels[v] for v in f] for f in oriented]
    separators={}
    with ctx.workprec(precision):
        boxes=ip.boxes(points)
        volume=sum((ip.dot(boxes[f[0]],ip.cross(boxes[f[j]],boxes[f[j+1]]))
                    for f in faces for j in range(1,len(f)-1)),arb(0))
        if not (volume>0 or volume<0):return dict(certified=False,reason='Signed volume orientation unresolved')
        if volume<0:faces=[f[::-1] for f in faces];volume=-volume
        # Every proper realization has the outward orientation selected by
        # signed volume and must satisfy these CLOSED kernel halfspaces.
        # An exact Farkas contradiction therefore excludes before embedding
        # tests. A surviving proposal is never acceptance: all face separators
        # and the exact/boundary kernel checks below are still required.
        normals=[];offsets=[]
        for f in faces:
            a,b,c=(boxes[v] for v in f[:3]);normal=ip.cross(ip.sub(b,a),ip.sub(c,a))
            normals.append(normal);offsets.append(ip.dot(normal,a))
        matrix=np.asarray([[float(x.mid()) for x in n] for n in normals]);rhs=np.asarray([float(x.mid()) for x in offsets])
        norms=np.max(np.abs(matrix),axis=1)
        if not np.isfinite(matrix).all() or not np.isfinite(rhs).all() or np.any(norms==0):
            return dict(certified=False,reason='Kernel proposal matrix nonfinite')
        proposal=linprog([0,0,0,-1],A_ub=np.column_stack((matrix/norms[:,None],np.ones(len(faces)))),
                         b_ub=rhs/norms,bounds=[(None,None)]*3+[(0,1)],method='highs')
        if not proposal.success:
            obstruction=_kernel_obstruction(faces,points,matrix,rhs,norms)
            if obstruction is not None:
                return dict(certified=False,**obstruction,separators_checked=0,seconds=monotonic()-start)
        for (i,f),(j,g) in combinations(enumerate(faces),2):
            if monotonic()>=deadline:return dict(certified=False,reason='Linear geometry allowance',separators_checked=len(separators))
            shared=sorted(set(f)&set(g))
            illegal=len(shared)>2 or (len(shared)==2 and any(
                (face.index(shared[0])-face.index(shared[1]))%len(face) not in (1,len(face)-1) for face in (f,g)))
            if illegal:return dict(certified=False,excluded=True,reason='Illegal prescribed face contact',faces=[i,j])
            def side(v):
                if not shared:return (*boxes[v],arb(1))
                ray=ip.sub(boxes[v],boxes[shared[0]])
                return ip.cross(ray,ip.sub(boxes[shared[1]],boxes[shared[0]])) if len(shared)==2 else ray
            rows=[side(v) for v in f if v not in shared]+[_row_neg(side(v)) for v in g if v not in shared]
            witness=_separator(rows)
            if witness is None:return dict(certified=False,reason='Strict face separator not certified',faces=[i,j],separators_checked=len(separators))
            separators[f'{i},{j}']=witness
        # Maximize a common normalized slack to prefer strict centers, while
        # permitting zero slack and verifying boundary equalities exactly.
        if not proposal.success:
            return dict(certified=False,reason='Kernel proposal unavailable',separators_checked=len(separators))
        rational=[_rational(x) for x in proposal.x[:3]];center=list(map(_ball,rational));exact_center=[runtime.A(q) for q in rational]
        margins=[b-ip.dot(n,center) for n,b in zip(normals,offsets)];boundary=[]
        for i,margin in enumerate(margins):
            if monotonic()>=deadline:return dict(certified=False,reason='Kernel witness allowance',separators_checked=len(separators))
            if margin>0:continue
            if margin<0:return dict(certified=False,reason='Proposed center violates a face plane')
            f=faces[i];a,b,c=(points[v] for v in f[:3])
            n=_exact_cross(_exact_sub(b,a),_exact_sub(c,a))
            exact_margin=_exact_dot(n,_exact_sub(a,exact_center))
            if exact_margin.sign()<0:return dict(certified=False,reason='Exact proposed center violates a face plane')
            boundary.append(dict(face=i,margin=exact_margin.text()))
        return dict(certified=True,geometry=dict(method='Rational face separators verified by outward intervals and exact closed-kernel witness',
                    proper_embedding=True,kernel_kind='closed_feasible' if boundary else 'strict_feasible',
                    oriented_faces=faces,face_pair_separators=separators,
                    visibility_center=[x.text() for x in exact_center],center_rational=[[q.numerator,q.denominator] for q in rational],
                    face_margin_enclosures=list(map(str,margins)),exact_boundary_margins=boundary,
                    signed_volume_times_six_enclosure=str(volume),precision=precision),seconds=monotonic()-start)


def classify_pose(faces,points,deadline=None,fallback=None):
    """Fast certificate followed by an explicitly supplied complete fallback."""
    remaining=5 if deadline is None else max(.001,min(5,deadline-monotonic()))
    result=certify_geometry(faces,points,seconds=remaining)
    if result.get('excluded'):return 'excluded',result
    if not result['certified']:
        if fallback is None:return 'open',result
        return fallback(faces,points,deadline)
    order=sorted(points)
    distances=[sum((x*x for x in _exact_sub(points[a],points[b])),runtime.A()).text()
               for a,b in combinations(order,2)]
    return 'admissible',dict(vertex_order=order,coordinates_exact=[[x.text() for x in points[v]] for v in order],
                             squared_distances_exact=distances,geometry=result['geometry'])
