"""Half-space infeasibility discovery; interval verification on a bounded box."""
from .linear_probe import np
from scipy.optimize import linprog
from .certificates import S,T
from .propagation_filter import vsub,cross,dot,midpoint,scale,add,ZERO
from collections import defaultdict


class KernelSolverError(ArithmeticError):
    """Numerical discovery failed; the caller must retain and record an error."""
    def __init__(self,message,resource_reasons=()):
        super().__init__(message)
        self.resource_reasons=list(resource_reasons)


def impossible_kernel(faces,P):
    edges=defaultdict(list)
    for f in faces:
        for u,v in zip(f,f[1:]+f[:1]):edges[tuple(sorted((u,v)))].append(1 if u<v else -1)
    if any(len(signs)!=2 or sum(signs)!=0 for signs in edges.values()):return False
    normals=[];rhs=[]
    for f in faces:
        if not all(v in P for v in f[:3]):continue
        a,b,c=[P[v] for v in f[:3]];normal=cross(vsub(b,a),vsub(c,a))
        normals.append(normal);rhs.append(dot(normal,a))
    if len(normals)<4:return False
    N=np.array([[midpoint(x) for x in row] for row in normals]);b=np.array([midpoint(x) for x in rhs])
    norms=np.linalg.norm(N,axis=1)
    if not np.all(np.isfinite(norms)) or not np.all(np.isfinite(b)):
        raise KernelSolverError('nonfinite star-kernel proposals')
    if np.any(norms<1e-8):return False
    # Wide coordinate enclosures can put the midpoint of the offset far
    # outside the coordinate box. Scale the whole row, including its offset,
    # to keep finite input in the numerical LP's accepted coefficient range.
    # Any positive row scaling preserves the zero-margin feasible set.
    scales=np.maximum(norms,np.abs(b))
    n=max(v for f in faces for v in f)+1
    for sign in (-1,1):
        fit=linprog([0,0,0,-1],A_ub=np.column_stack((sign*N/scales[:,None],np.ones(len(N)))),b_ub=sign*b/scales,bounds=[(-n,n)]*3+[(None,None)],method='highs')
        # This bounded-centre LP is always feasible (take margin sufficiently
        # negative) and has a finite optimal margin. A failed solve is neither
        # evidence for a kernel nor a usable exclusion proposal.
        if not fit.success or fit.status != 0:
            raise KernelSolverError('star-kernel LP failed: status='+str(fit.status)+
                                    '; '+str(fit.message),
                                    resource_reasons=['backend_iteration_limit'] if fit.status==1 else [])
        if np.shape(fit.x)!=(4,) or not np.all(np.isfinite(fit.x)):
            raise KernelSolverError('star-kernel LP returned invalid coordinates')
        if fit.x[3]>=-1e-7:return False
        if np.shape(fit.ineqlin.marginals)!=(len(normals),) or not np.all(np.isfinite(fit.ineqlin.marginals)):
            raise KernelSolverError('star-kernel LP returned invalid dual multipliers')
        weights=[max(0,int(round(float(-x/scale_factor)*T))) for x,scale_factor in zip(fit.ineqlin.marginals,scales)]
        total=[ZERO,ZERO,ZERO];right=ZERO
        for weight,normal,value in zip(weights,normals,rhs):
            right=add(right,scale(value,weight*sign))
            for j in range(3):total[j]=add(total[j],scale(normal[j],weight*sign))
        error=n*sum(max(abs(a),abs(b)) for a,b in total)
        if right[1]>=-error:return False
    return True
