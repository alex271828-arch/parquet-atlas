"""PSD dual discovery with escalating solver allowances and rigorous replay.

None means no application-level iteration cap. Clarabel 0.9 accepts only a
uint32 allowance per solve and cannot continue an interrupted solve, so a
MaxIterations result is retried from scratch with twice the allowance. Its
native integer ceiling remains explicit and never certifies exclusion.
"""
from .linear_probe import build,np,finite
from .certificates import verify_psd,fingerprint,T
from scipy import sparse
import clarabel,time


MAX_ITERATIONS = None
INITIAL_ITERATIONS = 80
BACKEND_MAX_ITERATIONS = (1 << 32) - 1


def backend_configuration():
    settings=clarabel.DefaultSettings()
    return dict(max_iterations=MAX_ITERATIONS,
                initial_attempt_iterations=INITIAL_ITERATIONS,
                native_iteration_ceiling=BACKEND_MAX_ITERATIONS,
                retry_policy='double the allowance after MaxIterations; no configured retry cap; native integer ceiling is reported as incomplete',
                continuation=False,
                equilibration_iterations=settings.equilibrate_max_iter,
                iterative_refinement_iterations=settings.iterative_refinement_max_iter,
                inner_iteration_policy='unchanged numerical algorithm parameters, not whole-filter resource cutoffs')


def check(faces,seconds=None,max_iterations=MAX_ITERATIONS):
    if max_iterations is not None and (type(max_iterations) is not int or
                                      not 0<=max_iterations<=BACKEND_MAX_ITERATIONS):
        raise ValueError('max_iterations must be None or an integer within the Clarabel uint32 range')
    if seconds is not None and (not np.isfinite(seconds) or seconds<0):
        raise ValueError('seconds must be None or a finite nonnegative number')
    started=time.monotonic()
    A,B,C,b,eq,_=build(faces);n,d=B.shape
    if not d:return dict(excluded=False,reason='zero dimension',applicable=False,resource_limited=False,resource_reasons=[],seconds=time.monotonic()-started)
    P=np.vstack((np.zeros((1,d)),B))
    pairs=[(i,j) for j in range(d) for i in range(j+1)]
    columns=[]
    for fi,i,j in eq:
        v=P[faces[fi][i]]-P[faces[fi][j]]
        columns.append([v[a]*v[c]*(1 if a==c else np.sqrt(2)) for a,c in pairs])
    columns=np.array(columns).T;count=len(eq)
    identity=np.array([1. if i==j else 0. for i,j in pairs])
    conic_a=sparse.vstack([-sparse.csc_matrix(columns),sparse.eye(count,format='csc'),-sparse.eye(count,format='csc')],format='csc')
    conic_b=np.concatenate([-identity,np.full(2*count,10000.)])
    allowance=INITIAL_ITERATIONS if max_iterations is None else max_iterations
    attempts=[]
    while True:
        settings=clarabel.DefaultSettings();settings.verbose=False
        settings.max_iter=allowance
        settings.time_limit=float('inf') if seconds is None else max(0.,seconds-(time.monotonic()-started))
        solution=clarabel.DefaultSolver(sparse.csc_matrix((count,count)),b,conic_a,conic_b,
            [clarabel.PSDTriangleConeT(d),clarabel.NonnegativeConeT(2*count)],settings).solve()
        status=str(solution.status)
        attempts.append(dict(status=status,allowance=allowance,iterations=getattr(solution,'iterations',None)))
        limit_reason={'MaxIterations':'iteration_limit','MaxTime':'time_limit'}.get(status)
        result=dict(excluded=False,dimension=d,status=status,
                    iterations=getattr(solution,'iterations',None),max_iterations=max_iterations,
                    attempt_iterations=allowance,solver_attempts=list(attempts),
                    native_iteration_ceiling=BACKEND_MAX_ITERATIONS,
                    resource_limited=limit_reason is not None,
                    resource_reasons=[limit_reason] if limit_reason else [],
                    seconds=time.monotonic()-started)
        if limit_reason:
            result.update(reason=limit_reason,filtering_complete=False)
        elif status in ('NumericalError','InsufficientProgress','CallbackTerminated','Unsolved'):
            result.update(reason='solver_incomplete',filtering_complete=False)
        # Even a limited solve can yield a valid, independently replayed proof.
        if solution.x is not None and np.isfinite(solution.obj_val) and solution.obj_val < -1e-6:
            value = finite(np.array(solution.x))
            amplitude = np.max(abs(value))
            if amplitude == 0:
                return result
            lam = [int(round(float(v)*T)) for v in value/amplitude]
            M=np.zeros((n,n))
            for coefficient,(fi,i,j) in zip(lam,eq):
                u,v=faces[fi][i]-1,faces[fi][j]-1
                for a,c,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
                    if a>=0 and c>=0:M[a,c]+=sgn*coefficient/T
            inv=np.linalg.pinv(A,rcond=1e-11);Y=finite(inv.T@M@(np.eye(n)-.5*inv@A))
            eigen,vectors=np.linalg.eigh(finite(B.T@M@B))
            F=finite(np.diag(np.sqrt(np.maximum(eigen,0)))@vectors.T@B.T)
            quantize=lambda matrix:[[int(round(float(v)*T)) for v in row] for row in matrix]
            certificate=dict(format='bounded-psd-metric-1',input_sha256=fingerprint(faces),Y=quantize(Y),F=quantize(F))
            certificate['lambda']=lam
            verified=verify_psd(faces,certificate)
            result.update(excluded=verified is not None,certificate=certificate if verified else None,
                          seconds=time.monotonic()-started,verification=verified)
            if verified is not None:return result
        if status!='MaxIterations' or max_iterations is not None:
            return result
        if allowance>=BACKEND_MAX_ITERATIONS:
            result.update(reason='backend_iteration_limit',resource_limited=True,
                          resource_reasons=['backend_iteration_limit'],filtering_complete=False)
            return result
        allowance=min(2*allowance,BACKEND_MAX_ITERATIONS)
