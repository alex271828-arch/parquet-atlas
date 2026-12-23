"""Two rational isogram patches, six relative-pose bars, two cosphere closures."""
import json
import hashlib
from pathlib import Path
from math import sin,cos,pi
from itertools import combinations
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares
import sys
V12=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(V12/'planner'))
from plan import topology
from flint import arb,ctx

def frameworks(faces,stars,edges):
    """Recognize two vertex contacts coupled by six unit bars and two four-sphere obligations."""
    graph={v:set() for v in stars}
    for a,b in edges:
        graph[a].add(b);graph[b].add(a)
    contacts={}
    for v,star in stars.items():
        sizes=[len(faces[f]) for a,b,f in star]
        if len(sizes)==4 and sizes[:2]==sizes[2:] and sum(Fraction(1,n) for n in sizes[:2])>Fraction(1,2):
            contacts[v]={z for a,b,f in star for z in faces[f]}
    for i,j in combinations(sorted(contacts),2):
        A,B=contacts[i],contacts[j]
        if A&B:continue
        bars=sorted((a,b) for a in A for b in graph[a]&B)
        if len(bars)!=6:continue
        cands={v:sorted(graph[v]&(A|B)) for v in graph if v not in A|B and len(graph[v]&(A|B))>=4}
        for x,y in combinations(sorted(cands),2):
            if y not in graph[x]:continue
            yield dict(stars=[i,j],seed_edges=[[i,stars[i][0][0]],[j,stars[j][0][0]]],
                       bars=bars,closure_vertices=[x,y],sphere_centers=[cands[x][:4],cands[y][:4]])

def configure(cycles, contact_pair=None, closing_pair=None):
    """Install one incidence-selected rational model in this single-process experiment."""
    global FACES,STARS,EDGES,FRAMEWORK,A_VERTEX,B_VERTEX,BARS,CENTERS
    FACES,STARS,EDGES=topology(cycles)
    FRAMEWORK=next((r for r in frameworks(FACES,STARS,EDGES)
                    if (contact_pair is None or set(r['stars'])==set(contact_pair))
                    and (closing_pair is None or set(r['closure_vertices'])==set(closing_pair))),None)
    if FRAMEWORK is None:raise ValueError('No matching two-contact bar/sphere construction')
    FRAMEWORK['faces_sha256']=hashlib.sha256(json.dumps(cycles,separators=(',',':')).encode()).hexdigest()
    A_VERTEX,B_VERTEX=FRAMEWORK['stars']
    BARS=FRAMEWORK['bars'];CENTERS=FRAMEWORK['sphere_centers']
    return FRAMEWORK

def use_default():
    return configure(json.loads((V12/'experiments/mixed-scope-C39/input.json').read_text())['faces'])

FACES=STARS=EDGES=FRAMEWORK=A_VERTEX=B_VERTEX=BARS=CENTERS=None

def vecadd(a,b):return [x+y for x,y in zip(a,b)]
def vecsub(a,b):return [x-y for x,y in zip(a,b)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def times(c,a):return [c*x for x in a]
def cross(a,b):return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
def norm2(a):return dot(a,a)
def determinant(M):return dot(M[0],cross(M[1],M[2]))
def trig(n, rigor):
    if rigor:
        s=(arb.pi()*(n-2)/n).sin();c=(arb.pi()*(n-2)/n).cos()
    else:
        s=sin(pi*(n-2)/n);c=cos(pi*(n-2)/n)
    return c,s
def cs(t):return (1-t*t)/(1+t*t),2*t/(1+t*t)

def patch(center,t,rigor=False):
    star=STARS[center]
    sizes=[len(FACES[f]) for a,b,f in star]
    cc,sc=trig(sizes[0],rigor); cd,sd=trig(sizes[1],rigor)
    k=(1-sc/(1+cc)*sd/(1+cd))/(1+sc/(1+cc)*sd/(1+cd))
    c1,s1=cs(t); c2,s2=cs(k/t)
    rays=[[1,0,0],[cc,sc,0],[cd*cc-sd*c2*sc,cd*sc+sd*c2*cc,sd*s2],[cd,-sd*c1,sd*s1]]
    verts={center:[0,0,0]}
    for (a,b,f),ra,rb in zip(star,rays,rays[1:]+rays[:1]):
        poly=FACES[f];i=poly.index(center)
        verts[a]=ra;verts[b]=rb
        if len(poly)==3:continue
        # Resolve all remaining face vertices in the basis of the two adjacent rays.
        c,s=trig(len(poly),rigor);ext=-c
        direction=-1 if poly[(i-1)%len(poly)]==a else 1
        if len(poly)!=5:
            x,y=0,0;dx,dy=1,0
            for j in range(1,len(poly)-1):
                x,y=x+dx,y+dy
                coeff_b=y/s;coeff_a=x-c*coeff_b
                verts[poly[(i+j*direction)%len(poly)]]=vecadd(times(coeff_a,ra),times(coeff_b,rb))
                dx,dy=ext*dx-s*dy,s*dx+ext*dy
            continue
        for j in (2,3):
            # Along +ra in the plane, turning each successive edge by 2*pi/n.
            # n=5 gives P2=(1+ext,sin(2pi/5)); P3 is the reflection of P2 in the bisector.
            coeff_b=1; coeff_a=1+ext-c
            if j==3:coeff_a,coeff_b=coeff_b,coeff_a
            p=poly[(i+direction*j)%5]
            verts[p]=vecadd(times(coeff_a,ra),times(coeff_b,rb))
    return verts

def rotation(q):
    qq=norm2(q);den=1+qq
    out=[]
    for i in range(3):
        e=[int(k==i) for k in range(3)]
        v=vecadd(vecadd(times(1-qq,e),times(2*q[i],q)),times(2,cross(q,e)))
        out.append(times(1/den,v))
    return list(zip(*out))

def cosphere(pts):
    ds=[vecsub(p,pts[0]) for p in pts[1:]]
    G=[[dot(a,b) for b in ds] for a in ds]; q=[G[i][i] for i in range(3)]
    adj=[cross(G[(i+1)%3],G[(i+2)%3]) for i in range(3)]
    return sum(q[i]*q[j]*adj[i][j] for i in range(3) for j in range(3))-4*determinant(G)

def coords(A,B,motion):
    R=rotation(motion[:3]);shift=motion[3:6]
    return {**A,**{b:vecadd(shift,[dot(row,p) for row in R]) for b,p in B.items()}}
def functions(p,with_closures=True):
    bars=[norm2(vecsub(p[a],p[b]))-1 for a,b in BARS]
    if with_closures:bars.extend(cosphere([p[v] for v in group]) for group in CENTERS)
    return bars
def model(values,rigor=False):
    return functions(coords(patch(A_VERTEX,values[6],rigor),patch(B_VERTEX,values[7],rigor),values[:6]))

def find_real(u,v):
    A=patch(A_VERTEX,u); B=patch(B_VERTEX,v)
    a=np.array([A[i] for i,j in BARS]);b=np.array([B[j] for i,j in BARS])
    def residual(x):
        R=np.array(rotation(x[:3]));delta=a-(b@R.T+x[3:])
        return np.sum(delta**2,axis=1)-1
    rng=np.random.default_rng(382)
    known=[]
    for i in range(120):
        x=rng.normal(0,1.2,6)
        ret=least_squares(residual,x,method='lm',max_nfev=300,xtol=1.e-12,ftol=1.e-12,gtol=1.e-12)
        if max(abs(residual(ret.x)))<1.e-8 and np.linalg.norm(ret.x)<30 and all(np.linalg.norm(k-ret.x)>1.e-5 for k in known):
            known.append(ret.x)
            return list(ret.x)+[u,v]
    return None

if __name__=='__main__':
    use_default()
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--samples',type=int,default=1);args=ap.parse_args()
    for u,v in [(0.5,0.5),(0.25,0.25),(0.2,0.4),(1.,1.),(0.4,0.8),(0.8,0.4),(0.1,0.1)]:
        x=find_real(u,v)
        if x:
            print(x, model(x));break
