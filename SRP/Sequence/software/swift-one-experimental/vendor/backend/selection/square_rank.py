"""Rank the square right-angle equation and the division-free four-anchor equation.

The explicit sheet below is a smooth extension of the closing equations away
from their common zero set. The fourth parallelogram vertex is constructed
also when F is nonzero, which suffices for evaluating this differential.
"""
from time import monotonic
from pathlib import Path
import hashlib,importlib.util,json
from flint import ctx
from .rank import Jet,Irregular,variables,circle,classify_pairs,_schedule

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(c,x):return tuple(c*t for t in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def residuals(t,v,charts,word):
    """Actual chart conventions and sign bits of square/square.cpp."""
    one,zero=Jet.of(1),Jet.of(0)
    phi=(one+Jet.of(5).sqrt())/2;beta=(1-phi)/2
    st=(1-beta*beta).sqrt();rt=Jet.of(3).sqrt()/2;k0=beta+one/2
    o=(zero,zero,zero);j=(one,zero,zero);k=(beta,st,zero)
    u=add(k,scale(phi,j));z=add(j,scale(phi,k))
    def wing(j,u,angle):
        c,s=angle;e=sub(u,j);f=sub(o,j)
        tangent=scale(1/st,sub(f,scale(beta,e)))
        x=add(scale(one/2,e),scale(rt,add(scale(c,tangent),scale(s,cross(e,tangent)))))
        y=sub(scale(k0/(1+dot(x,f)),add(x,f)),e)
        return [add(j,x),add(j,add(y,scale(phi,x))),add(j,add(x,scale(phi,y))),add(j,y)]
    def hub(o,u,v,bit):
        x,y=sub(u,o),sub(v,o);g=dot(x,y)
        foot=scale(one/(2*(1+g)),add(x,y))
        # Signed height up to positive pivot normalization:
        # disc=(1-g)(g+1/2), normal=(x×y)/(1-g²).
        disc=((1-g)*(g+one/2)).sqrt()
        return add(o,add(foot,scale(disc*(1 if word&(1<<bit) else -1)/(1-g*g),cross(x,y))))
    left=wing(j,u,circle(t,charts[0]));right=wing(k,z,circle(v,charts[1]))
    H=hub(o,left[3],right[3],0)
    L=hub(left[3],left[2],H,1);R=hub(right[3],right[2],H,2)
    F=dot(sub(L,H),sub(R,H));S=add(L,sub(R,H))
    l=hub(L,left[2],S,3);r=hub(R,right[2],S,4);peak=hub(S,l,r,5)
    p,q,w=sub(right[2],r),sub(peak,r),sub(right[1],r)
    g=dot(p,q);d=dot(add(p,q),w)-(1+g)*dot(w,w);b=dot(cross(p,q),w)
    G=(1-g)*d*d-2*(1+2*g)*b*b
    return {'right_angle':F,'four_unit_anchors':G}


def recognized_model(faces):
    path=Path(__file__).resolve().parent.parent/'square/model.py'
    spec=importlib.util.spec_from_file_location('srp_rank_square_model',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return next(module.recognize(faces),None)


def witness(faces,*,samples=64,seconds=2,precision=144):
    m=recognized_model(faces);result=dict(model=m,scope='Only smooth independence of the two residual functions on one open signed chart; no existence, absence or root transversality conclusion.')
    if m is None:return dict(result,status='unrecognized')
    result['right_angle']=[m['l'],m['h'],m['r']]
    result['four_unit_anchors']=[m[k] for k in ('rr','rb','cap','ra')]
    result['unit_neighbor']=m['end']
    result['resultant_extension']='The fourth square point uses the parallelogram rule even when the right-angle equation is not zero.'
    start=monotonic();tries=0
    with ctx.workprec(precision):
        for point,charts in _schedule(samples):
            for word in range(64):
                if seconds and monotonic()-start>=seconds:return dict(result,status='unwitnessed',attempts=tries,seconds=monotonic()-start)
                tries+=1
                try:jets=residuals(*variables(*point),charts,word)
                except Irregular:continue
                cert=classify_pairs(jets)
                if cert:
                    return dict(result,status='witness',certificate=dict(**cert[0],sample=list(map(str,point)),charts=charts,signed_word=word),precision_bits=precision,attempts=tries,seconds=monotonic()-start)
    return dict(result,status='unwitnessed',attempts=tries,seconds=monotonic()-start)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('faces',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    raw=a.faces.read_bytes();out=witness(json.loads(raw)['faces'])
    out['face_sha256']=hashlib.sha256(raw).hexdigest()
    with a.out.open('x') as f:json.dump(out,f,indent=2)
    print(out['status'],out.get('attempts'),out.get('seconds'))
