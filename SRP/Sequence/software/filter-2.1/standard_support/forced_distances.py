"""On-demand rigorously enclosed distances from global face equations."""
from .linear_probe import build,np,finite
from .certificates import S,T,chord,fingerprint,distance_bound
from itertools import combinations
from .metric_filter import key

class ForcedDistances(dict):
    def __init__(self,faces,initial):
        super().__init__(initial)
        self._verified={}
        self.faces=faces;A,B,C,b,self.eq,pairs=build(faces);n,d=B.shape
        if not d:
            self.proposals = {}
            return
        self.n=n;P=np.vstack((np.zeros((1,d)),B));allpairs=list(combinations(range(n+1),2))
        delta=np.array([P[u]-P[v] for u,v in allpairs])
        Q=np.array([delta[:,u]*delta[:,v]*(1 if u==v else 2) for u,v in pairs]).T
        coeff=finite(Q@np.linalg.pinv(C,rcond=1e-10));error=np.max(abs(finite(coeff@C-Q)),axis=1)
        self.proposals={pair:coef for pair,coef,e in zip(allpairs,coeff,error) if e<1e-8 and pair not in self}
        self.inv=np.linalg.pinv(A,rcond=1e-11);self.factor=np.eye(n)-.5*self.inv@A
    def fresh_seed(self, faces, initial):
        # Each seed must discover distances in exactly its own order. Only
        # immutable geometry and seed-independent verified bounds are shared.
        if faces != self.faces:
            raise ValueError('distance cache belongs to another map')
        clone=ForcedDistances.__new__(ForcedDistances)
        dict.__init__(clone,initial)
        clone.__dict__.update(self.__dict__)
        return clone
    def __missing__(self,pair):
        if pair in self._verified:
            self[pair]=self._verified[pair]
            return self[pair]
        lam=[int(round(float(v)*T)) for v in self.proposals[pair]];M=np.zeros((self.n,self.n))
        for c,(fi,i,j) in zip(lam,self.eq):
            u,v=self.faces[fi][i]-1,self.faces[fi][j]-1
            for a,z,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
                if a>=0 and z>=0:M[a,z]+=sgn*c/T
        u,v=pair;u-=1;v-=1
        for a,z,sgn in ((u,u,-1),(v,v,-1),(u,v,1),(v,u,1)):
            if a>=0 and z>=0:M[a,z]+=sgn
        Y=finite(self.inv.T@M@self.factor)
        cert=dict(input_sha256=fingerprint(self.faces),vertices=list(pair),Y=[[int(round(float(v)*T)) for v in row] for row in Y]);cert['lambda']=lam
        bound=distance_bound(self.faces,cert);self[pair]=self._verified[pair]=bound;return bound
