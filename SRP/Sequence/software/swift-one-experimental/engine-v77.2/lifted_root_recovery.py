"""Generic bounded algebraic recognition followed by exact root validation.

FLINT qqbar_guess is heuristic (https://flintlib.org/doc/qqbar/index.html).
Its output is only a proposal. Every accepted coordinate vector is checked
exactly against the original equations and exact point reconstruction, and is
proved to lie in an independently certified unique-root neighbourhood.
All allocation uses the exported public FLINT vector allocation functions.
"""
from pathlib import Path
import ctypes,json,time,subprocess,sys,argparse
import numpy as np
from flint import arb,arb_mat,ctx
from lifted_exact_seed import ExactSeedVerifier,Closure,runtime
from one_parameter.geometry import enclosure
import algebraic


ptr=ctypes.c_void_p;slong=ctypes.c_long
acb_alloc=algebraic.bind('_acb_vec_init',[slong],ptr)
acb_clear=algebraic.bind('_acb_vec_clear',[ptr,slong])
acb_set_arb=algebraic.bind('acb_set_arb',[ptr,ptr])
set_ball_text=algebraic.bind('arb_set_str',[ptr,ctypes.c_char_p,slong],ctypes.c_int)
guess=algebraic.bind('qqbar_guess',[ptr,ptr,slong,slong,ctypes.c_int,slong],ctypes.c_int)
is_real=algebraic.bind('qqbar_is_real',[ptr],ctypes.c_int)


def recognize_scalar(ball,max_degree=16,max_bits=64):
    """Return an exact real algebraic proposal, or None; never certify a root."""
    if not ball.is_finite():return None
    if not 1<=max_degree<=16 or not 1<=max_bits<=256:
        raise ValueError('Recognition limits exceed the bounded helper policy')
    real=algebraic.ball_alloc(1);complex_ball=acb_alloc(1)
    try:
        text=ball.str(int(ctx.prec*.30103)+16,more=True).encode('ascii')
        if set_ball_text(real,text,ctx.prec)!=0:raise ValueError('FLINT rejected an Arb enclosure')
        acb_set_arb(complex_ball,real);result=runtime.A()
        success=guess(result.p,complex_ball,max_degree,max_bits,0,ctx.prec)
        if not success or not is_real(result.p):return None
        if result.degree()>max_degree:raise ArithmeticError('Recognition violated degree bound')
        if not enclosure(result).overlaps(ball):return None
        return result
    finally:
        acb_clear(complex_ball,1);algebraic.ball_clear(real,1)


def certify_local_root(model,center,radius):
    """Brouwer inclusion plus uniqueness for a square polynomial system."""
    if len(model.rows)!=model.n:raise ValueError('Existence test needs a square system')
    x=[arb(float(v))+arb(0,radius)for v in center];mid=[v.mid()for v in x]
    if any(not v.is_finite()for v in x):return None
    J=model.jacobian(x)
    numeric=np.array([[float(v.mid())for v in row]for row in J])
    try:inverse=np.linalg.inv(numeric)
    except np.linalg.LinAlgError:return None
    if not np.isfinite(inverse).all():return None
    C=arb_mat([[arb(float(v))for v in row]for row in inverse])
    error=arb_mat(np.eye(model.n,dtype=int).tolist())-C*arb_mat(J)
    image=arb_mat([[v]for v in mid])-C*arb_mat([[v]for v in model.values(mid)])+error*arb_mat([[v-m]for v,m in zip(x,mid)])
    inside=all(x[i].lower()<image[i,0].lower()and image[i,0].upper()<x[i].upper()for i in range(model.n))
    norms=[sum((error[i,j].abs_upper()for j in range(model.n)),arb(0))for i in range(model.n)]
    if inside and all(v<1 for v in norms):return dict(box=x,contraction=max(float(v.upper())for v in norms),radius=radius)
    return None


def recover_exact_root(model,center,*,max_degree=16,max_bits=64,target_bits=220):
    """Recover an exact root without external exact seed coordinates.

    A failed proposal remains unresolved. It never removes any search box.
    The passed model must have been constructed at the current high precision,
    because its coefficient enclosures are cached during construction.
    """
    if ctx.prec<target_bits+64:raise ValueError('Insufficient outward working precision')
    began=time.monotonic();root=None
    for radius in(.001,.0003,.0001,.00003,.00001,.000003,.000001):
        root=certify_local_root(model,center,radius)
        if root is not None:break
    if root is None:return dict(status='OPEN',reason='No certified local root neighbourhood')
    refined=root['box'];target=arb(2)**(-target_bits)
    for round in range(8):
        answer=model.contract(refined,iterations=12)
        if answer['excluded']:raise ArithmeticError('Contractor excluded an established root')
        refined=answer['box']
        if all(v.rad()<target for v in refined):break
    if not all(v.rad()<target for v in refined):
        return dict(status='OPEN',reason='Insufficient coordinate accuracy',max_radius=max(float(v.rad())for v in refined))
    values=[];degrees=[]
    for index,ball in enumerate(refined):
        value=recognize_scalar(ball,max_degree,max_bits)
        if value is None:return dict(status='OPEN',reason='Coordinate recognition failed',coordinate=index,
            recognized_degrees=degrees,seconds=time.monotonic()-began)
        values.append(value);degrees.append(value.degree())
    verifier=ExactSeedVerifier(model);raw=[runtime.A()for _ in range(verifier.R.ngens)]
    for i,value in zip(verifier.active,values):raw[i]=value
    points={v:tuple(verifier.evaluate(p,raw)*(verifier.scale if axis==1 else 1)
                    for axis,p in enumerate(point))for v,point in verifier.reduced['points'].items()}
    try:checked=verifier.verify(points)
    except ValueError as error:return dict(status='OPEN',reason='Exact proposal rejected: '+str(error),degrees=degrees,seconds=time.monotonic()-began)
    if checked['exact_values']!=values:raise ArithmeticError('Proposal coordinate map differs from reconstructed root')
    if not all(b.contains(enclosure(v))for b,v in zip(root['box'],values)):
        return dict(status='OPEN',reason='Exact root is not proved inside the isolated neighbourhood',seconds=time.monotonic()-began)
    return dict(status='EXACT_ROOT',coverage_complete=False,admissibility_checked=False,points=points,exact_values=values,box=root['box'],refined_box=refined,
        degrees=degrees,local_contraction=root['contraction'],radius=root['radius'],
        original_equations=checked['original_equations'],reduced_equations=checked['reduced_equations'],
        seconds=time.monotonic()-began)


