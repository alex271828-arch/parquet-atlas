"""Propagate globally forced coordinates with rigorously bounded residuals."""
from .linear_probe import np,finite
from .certificates import S,T,cosine,ceildiv

class AffinePropagation:
    def __init__(self,faces):
        self.n=max(v for f in faces for v in f)+1;self.rows=[];self.cache={}
        for f in faces:
            c=cosine(len(f),1);a=(S+2*c[0],S+2*c[1])
            for k in range(len(f)-3):
                row={f[k]:(-S,-S),f[k+1]:a,f[k+2]:(-a[1],-a[0]),f[k+3]:(S,S)}
                self.rows.append(row)
        A=np.zeros((len(self.rows),self.n))
        for i,row in enumerate(self.rows):
            for j,(a,b) in row.items():A[i,j]=(a+b)/(2*S)
        self.A=A
    def propagate(self,P):
        labels=tuple(sorted(P))
        if labels not in self.cache:
            units = np.eye(self.n)[list(labels)]
            matrix = np.vstack((self.A, units))
            try:
                inverse = np.linalg.pinv(matrix, rcond=1e-11)
            except np.linalg.LinAlgError:
                # Retry the numerical proposal with the QR-based LAPACK driver.
                # Every resulting coefficient still passes the integer residual bound below.
                from scipy.linalg import svd
                try:
                    left, values, right = svd(matrix, full_matrices=False, lapack_driver='gesvd')
                except np.linalg.LinAlgError:
                    self.cache[labels] = []
                    return False
                keep = values > 1e-11 * values[0]
                inverse = (right[keep].T / values[keep]) @ left[:, keep].T
            projection=finite(finite(inverse)@matrix);reps=[]
            for v in range(self.n):
                if v in P or np.max(abs(projection[v]-np.eye(self.n)[v]))>1e-8:continue
                coef=[int(round(float(x)*T)) for x in inverse[v]]
                lo=[0]*self.n;hi=[0]*self.n;lo[v]=hi[v]=-S*T
                for c,row in zip(coef,self.rows):
                    for j,(a,b) in row.items():lo[j]+=min(c*a,c*b);hi[j]+=max(c*a,c*b)
                weights=coef[len(self.rows):]
                for j,c in zip(labels,weights):lo[j]+=c*S;hi[j]+=c*S
                # All coordinates have magnitude at most n: a seed vertex is
                # the origin and every graph edge has length one.
                error=self.n*sum(max(abs(a),abs(b)) for a,b in zip(lo,hi))
                reps.append((v,weights,error))
            self.cache[labels]=reps
        changed=False
        for v,weights,error in self.cache[labels]:
            result=[]
            for axis in range(3):
                lo=hi=0
                for j,c in zip(labels,weights):
                    a,b=P[j][axis];lo+=min(c*a,c*b);hi+=max(c*a,c*b)
                result.append(((lo-error)//T,ceildiv(hi+error,T)))
            P[v]=tuple(result);changed=True
        return changed
