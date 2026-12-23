"""Numerical center diagnostics only, never used for exclusion."""
from pathlib import Path
import collections, json, sys
from itertools import product
import numpy as np
ph=(1+5**.5)/2;be=(1-ph)/2;rt=3**.5/2;st=(1-be*be)**.5
o=np.array([0.,0,0]);j=np.array([1.,0,0]);k=np.array([be,st,0]);u=k+ph*j;v=j+ph*k
def wing(j,u,t,c):
    e=u-j;f=o-j;n=(f-be*e)/st
    x=.5*e+rt*(c*(1-t*t)/(1+t*t)*n+2*t/(1+t*t)*np.cross(e,n))
    y=(.5+be)*(x+f)/(1+x@f)-e
    return j+x,j+y+ph*x,j+x+ph*y,j+y
def lift(o,a,b,sign):
    e=a-o;f=b-o;g=e@f
    h2=(1+2*g)/(2*(1-g));foot=(e+f)/2
    if not np.isfinite(g) or g>=1 or h2<0:return np.zeros(3)+np.nan,g
    return o+(foot+sign*np.sqrt(h2)*np.cross(e,f))/(1+g),g
def center(t,v,s,cs=(1,1)):
    lx,la,lb,ly=wing(j,u,t,1-2*cs[0]);rx,ra,rb,ry=wing(k,j+ph*k,v,1-2*cs[1]);sg=[1 if s>>i&1 else -1 for i in range(6)]
    h,g0=lift(o,ly,ry,sg[0]);l,g1=lift(ly,lb,h,sg[1]);r,g2=lift(ry,rb,h,sg[2]);S=l+r-h
    p,g3=lift(l,lb,S,sg[3]);q,g4=lift(r,rb,S,sg[4]);cap,g5=lift(S,p,q,sg[5])
    return {'g':np.around([g0,g1,g2,g3,g4,g5],7),'F':np.round((l-h)@(r-h),6)},[o,j,u,(globals()['v']),k,lx,la,lb,ly,rx,ra,rb,ry,h,l,S,r,p,q,cap]
def summary(path):
    a=json.loads(path.read_bytes());r=np.load(path.parent/a['file'])['rows'];d=a['depth'];groups=collections.defaultdict(list)
    for q in r:groups[tuple(int(x) for x in [q[0],q[1],q[2]>>(d-6),q[3]>>(d-6)])].append(q)
    labels=[f for f in a['config']['model'].values()]
    for key,ls in groups.items():
        clip=np.array(ls);mean=np.mean(clip[:,2:4].astype(float),axis=0)
        tt,gg=(-1+2*(mean+.5)/2**d)
        print(key,'ranges',len(ls),np.round([tt,gg],7),'words',hex(int(np.bitwise_or.reduce(clip[:,4]))))
        for w in range(64):
            if not np.any((clip[:,4]>>w)&1):continue
            info,P=center(tt,gg,w,cs=key[:2]); hits=[]
            for i in range(len(P)):
                for b in range(i):
                    if np.linalg.norm(P[i]-P[b])<.01:hits.append((labels[i],labels[b]))
            if w<5 or sum(1 for y in range(64) if np.any((clip[:,4]>>y)&1))<16:print(w,info,hits)
if __name__=='__main__':summary(Path(sys.argv[1]))
