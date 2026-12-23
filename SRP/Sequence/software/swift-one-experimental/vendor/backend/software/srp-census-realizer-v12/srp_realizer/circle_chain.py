"""Exhaustive anchored circle-chain completion after an exact family reduction.

Recognition supplies a possible reduction, never a finiteness assertion. Only
an algebraic proof that every admissible chain is coaxial authorizes this
finite bank; unsupported patterns return to the ordinary continuation path.
"""
import sympy as S
from .arithmetic import ExactArithmetic, Undecided
from .circle_chain_patterns import detect
from .spheres import intersect_spheres
from .result_contracts import require_complete


def _coaxial_tip_banks(points, pattern, arithmetic):
    """All common-circle-parameter unit-distance tips on a recognized arc.

    A common parameter gives signed radius rho=h+r*cos(theta). Unit spacing
    forces rho²=R²; the height is ±sqrt(r²-(rho-h)²). Both signed radii and
    both heights are retained. An exact tangent contributes once.
    """
    a=arithmetic
    radius=S.sqrt(pattern['circle_radius_squared'])
    apothem=S.sqrt(pattern['edge_apothem_squared'])
    normal=pattern['path_normal']
    normal_length=S.sqrt(a.dot(normal,normal))
    a.prepare_field({0:(radius,apothem,normal_length)})
    radius,apothem,normal_length=(a.simplify(x) for x in (radius,apothem,normal_length))
    if a.sign(radius)<=0 or a.sign(apothem)<=0 or a.sign(normal_length)<=0:
        raise Undecided('Recognized circle frame is degenerate')
    center=pattern['circle_center']
    midpoints=[tuple(a.simplify((x+y)/2) for x,y in zip(points[u],points[v]))
               for u,v in zip(pattern['arc'],pattern['arc'][1:])]
    result=[]
    for radial_sign in (-1,1):
        rho=radial_sign*radius
        height_squared=a.simplify(pattern['tip_circle_radius_squared']-(rho-apothem)**2)
        sign=a.sign(height_squared)
        if sign<0:continue
        height=S.sqrt(height_squared)
        a.prepare_field({0:(height,S.Integer(0),S.Integer(0))})
        height=a.simplify(height)
        for height_sign in (-1,1) if sign else (0,):
            tips=[tuple(a.simplify(o+(rho/apothem)*(m-o)+height_sign*height*n/normal_length)
                        for o,m,n in zip(center,midpoint,normal)) for midpoint in midpoints]
            bank=dict(zip(pattern['tips'],tips))
            a.prepare_field(bank)
            # Field normalization is an exact identity optimization; no
            # geometric predicate is decided by a small numerical residual.
            bank={v:tuple(a.simplify(x) for x in xyz) for v,xyz in bank.items()}
            result.append(dict(points=bank,radial_sign=radial_sign,height_sign=height_sign))
    return result


def coaxial_poses(points, pattern, arithmetic=None):
    """Complete metric placements within the proven coaxial subfamily only.

    This constructor alone does not assert that the full circle-chain family
    is coaxial. The public orchestrator must obtain that separate proof.
    """
    a=arithmetic or ExactArithmetic()
    closure_size=pattern.get('closure_size',5)
    if closure_size not in (4,5):raise Undecided('Unsupported circle-chain closing polygon size')
    lam=S.simplify(2*S.cos(2*S.pi/closure_size))
    opposite_scale=1+lam
    poses=[];construction=[]
    for bank in _coaxial_tip_banks(points,pattern,a):
        b=[bank['points'][v] for v in pattern['tips']]
        d=a.sub(b[2],b[1])
        fourth=tuple(a.simplify(x-opposite_scale*y) for x,y in zip(b[3],d))
        centers=[b[0],b[1],b[2],fourth]
        a.prepare_field(dict(enumerate(centers)))
        centers=[tuple(a.simplify(x) for x in row) for row in centers]
        answer=intersect_spheres(centers,[S.Integer(1),S.Integer(1),2+lam,S.Integer(1)],a)
        if answer['status']=='family':
            # Noncollinearity of the first three recognized arc tips should
            # prevent this. Never silently omit a surviving continuous set.
            raise Undecided('Coaxial closing sphere intersection is not finite')
        require_complete(answer,'Coaxial closing sphere intersection')
        construction.append(dict(radial_sign=bank['radial_sign'],height_sign=bank['height_sign'],
                                 affine_rank=answer['affine_rank'],placements=len(answer['points'])))
        for qi,q in enumerate(answer['points']):
            pose=dict(points);pose.update(bank['points'])
            pentagon=pattern['pentagon'];relative=a.sub(q,b[1])
            pose[pentagon[1]]=q
            if closure_size==5:
                pose[pentagon[2]]=tuple(a.simplify(x+opposite_scale*y+z) for x,y,z in zip(b[1],relative,d))
            pose[pentagon[-2]]=tuple(a.simplify(x+opposite_scale*y) for x,y in zip(q,d))
            a.prepare_field(pose)
            pose={v:tuple(a.simplify(x) for x in xyz) for v,xyz in pose.items()}
            poses.append(dict(id=f"r{bank['radial_sign']}h{bank['height_sign']}q{qi}",points=pose))
    return dict(status='finite' if poses else 'empty',complete=True,poses=poses,
                construction=construction,method='coaxial circle tips and exact sphere intersection')


def try_circle_chain(points, faces, ids, arithmetic=None, progress=None):
    """Run the optional regional strategy within a hard, shared allowance."""
    from .optional_work import bounded_call
    return bounded_call('circle',points,faces,ids,arithmetic,progress)


def _try_circle_chain_impl(points, faces, ids, arithmetic=None, progress=None):
    """Try exact circle-chain reductions; return a complete bank or None.

    A successful bank adds the ten recognized faces. The following
    polygon is used only as a necessary target constraint in the algebraic
    reduction; its new tip and remaining face vertices are left for ordinary
    finite-star growth. Embedding checks remain the caller's responsibility.
    This optional route is scheduled only when that extra constraint exists;
    other regions retain their ordinary continuation path unchanged.
    """
    from .circle_chain_algebra import certify_coaxial_only
    a=arithmetic or ExactArithmetic()
    for pattern in detect(faces,points,a,require_followup=True):
        followups=pattern['followups']
        for followup in followups:
            if progress is not None:
                progress('circle_chain_reduction_started',faces=pattern['face_indices'],
                         has_followup=followup is not None)
            reduction=certify_coaxial_only(pattern['step_cosine'],pattern['edge_apothem_squared'],
                next_chord_squared=None if followup is None else followup['required_chord_squared'],
                closure_size=pattern.get('closure_size',5))
            if reduction['status']=='unsupported':continue
            if reduction['status']=='empty':
                require_complete(reduction,'Empty circle-chain algebraic reduction')
                return dict(reduction,face_indices=sorted(set(ids)|set(pattern['face_indices'])),
                            pattern=pattern,followup=followup,
                            method='proved empty anchored circle-chain closure')
            if reduction['status']!='coaxial_only'  or reduction.get('complete') is not True:
                raise Undecided('Circle-chain reduction did not provide a complete coaxial proof')
            if progress is not None:
                progress('circle_chain_coaxial_reduction',faces=pattern['face_indices'])
            answer=coaxial_poses(points,pattern,a)
            require_complete(answer,'Coaxial circle-chain pose bank')
            return dict(answer,face_indices=sorted(set(ids)|set(pattern['face_indices'])),
                        pattern=pattern,followup=followup,
                        proof=reduction['proof'],method='proved finite anchored circle-chain completion')
    return None
