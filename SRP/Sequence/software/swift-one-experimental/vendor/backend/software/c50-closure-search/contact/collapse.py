"""Exact identification of the two additional isolated disk coordinates on the support boundary."""
from pathlib import Path
import argparse,json
from itertools import combinations
from sympy import QQ,sqrt
from flint import arb,ctx
from lift import add as plus,sub as subtract,dot as dp,cross as cp,mul as times
from search import digest,recognize
from controls import positive_bits,parameter

K=QQ.algebraic_field(sqrt(5))
Q=lambda n:K.convert(n)
ph=(Q(1)+K.from_sympy(sqrt(5)))/2;be=(1-ph)/2
basis=[tuple(Q(i==j) for j in range(4)) for i in range(4)]
origin=(Q(0),)*4

def determinant(m):
    if not m:return Q(1)
    return sum(((-1)**i*m[0][i]*determinant([r[:i]+r[i+1:] for r in m[1:]]) for i in range(len(m))),Q(0))

def gram(h):
    return [[Q(1),be,Q(1)/2,Q(1)/2],[be,Q(1),be,Q(1)/2],[Q(1)/2,be,Q(1),h],[Q(1)/2,Q(1)/2,h,Q(1)]]
def dot(g,a,b):
    return sum((g[i][j]*a[i]*b[j] for i in range(4) for j in range(4)),Q(0))
def real(v):
    z=arb(0)
    for c in v.to_list():z=z*arb(5).sqrt()+arb(str(c))
    return z
def physical(v,b):
    c=list(map(real,v))
    return tuple(sum((x*p[j] for x,p in zip(c,b)),arb(0)) for j in range(3))

def exact_second(fs):
    E,F,X,U=basis
    A=plus(times(ph,E),F);B=plus(E,times(ph,F))
    Y=subtract(times((Q(1)/2+be)/(1+be),plus(X,F)),E)
    q=plus(Y,times(Q(1)/ph,subtract(X,F)))
    P={10:origin,6:origin,5:E,9:F,19:X,0:U,2:A,8:B,11:q,3:F,18:Y,
       25:plus(X,times(ph,Y)),26:plus(Y,times(ph,X)),12:plus(F,times(ph,q)),13:plus(q,times(ph,F)),
       4:plus(F,times(ph,subtract(A,U))),7:plus(A,times(ph,subtract(F,U))),14:F,15:U,16:A}
    gap=subtract(P[7],P[13]);s0=dot(gram(Q(0)),gap,gap)-1;s1=dot(gram(Q(1)),gap,gap)-1
    h=-s0/(s1-s0);g=gram(h)
    # The left upper 3x3 is positive definite and the last column has zero
    # Schur complement, so the four rays admit an exact 3-dimensional Gram lift.
    minors=[determinant([r[:m] for r in g[:m]]) for m in range(1,5)]
    if not all(real(a)>0 for a in minors[:3]) or minors[3]!=Q(0):raise ArithmeticError('Not a real rank-three Gram lift')
    # 1 is the reflection of 8 in the plane of the consecutive corners 3,0,2.
    a=subtract(U,F);b=subtract(A,F);r=subtract(B,F);ma,mb,mc=dot(g,a,a),dot(g,a,b),dot(g,b,b)
    ra,rb=dot(g,a,r),dot(g,b,r);D=ma*mc-mb*mb
    foot=plus(F,plus(times((mc*ra-mb*rb)/D,a),times((ma*rb-mb*ra)/D,b)))
    P[1]=subtract(times(2,foot),B)
    disk=[face for face in fs if set(face)<=P.keys()]
    if len(disk)!=21:raise ValueError('Unexpected induced disk')
    for face in disk:
        for i,j in combinations(range(len(face)),2):
            v=subtract(P[face[i]],P[face[j]])
            if dot(g,v,v)!=(Q(1) if min(j-i,len(face)+i-j)==1 else ph*ph):
                raise ArithmeticError(('Exact face mismatch',face,i,j))
    u=real(be);st=(1-u*u).sqrt()
    E3=(arb(1),arb(0),arb(0));F3=(u,st,arb(0))
    x_y=u/(2*st);x_z=(1-arb(1)/4-x_y*x_y).sqrt();u_y=(1-u)/(2*st)
    coords=[]
    for sign in (1,-1):
        X3=(arb(1)/2,x_y,sign*x_z);U3=(arb(1)/2,u_y,(real(h)-arb(1)/4-u_y*x_y)/X3[2])
        coords.append({v:physical(p,[E3,F3,X3,U3]) for v,p in P.items()})
    return coords,dict(gram_ux=str(K.to_sympy(h)),leading_minors=[str(K.to_sympy(z)) for z in minors],exact_face_count=len(disk))

def match(P,roles,ref):
    X={k:P[v] for k,v in roles.items() if v in P}
    e=subtract(X['e'],X['o']);f=subtract(X['f'],X['o']);x=subtract(X['x'],X['o']);beta=(1-arb(5).sqrt())/4
    b=times(1/(1-beta**2).sqrt(),subtract(f,times(beta,e)));n=cp(e,b);rt=arb(3).sqrt()/2
    chart,t=parameter(dp(x,b)/rt,dp(x,n)/rt)
    first=ref['isolation']['center'];power=ref['isolation']['radius_power'];small=[arb(q)+arb(0,arb((1,-power))) for q in first]
    if ref['charts']!=[1-2*chart,1] or not small[0].contains(t) or not small[1].contains(arb(0)):return None
    groups=[('hub','e','a','p'),('q','x','p','d'),('r','p','q','hub'),('middle','hub','a','r'),('left','a','middle','b'),('right','r','middle','tip')]
    computed=[positive_bits(*[X[k] for k in group]) for group in groups]
    # On the verified induced disk the other neighbor of 'left' along the
    # outer pentagon is 16. Look up its exact original label from the faces.
    E=subtract(X['right'],X['left']);h=dp(subtract(P[ref['outer']],X['left']),cp(E,subtract(X['b'],X['left'])))
    computed.append([0,1] if h.contains(0) else [int(h>0)])
    return str(t) if all((sign+1)//2 in bits for sign,bits in zip(ref['signs'],computed)) else None

def main(a):
    case=a.input.read_bytes();faces=json.loads(case)['faces'];roots=json.loads(a.starts.read_bytes());src=json.loads(a.extra.read_bytes());former=json.loads(a.prior.read_bytes())
    assert digest(case)==roots['face_sha256']==former['body_sha256']
    if digest(a.starts.read_bytes())!=src['source_sha256']:raise ValueError('isolators differ')
    model=recognize(faces)[0];m=model['roles'];a4=m['left'];b7=m['right']
    pent=next(f for f in faces if len(f)==5 and {a4,b7}<=set(f));i=pent.index(a4);step=1 if pent[(i+1)%5]==b7 else -1
    refs=[]
    for z in src['rows']:
        row=roots['rows'][z['index']]
        refs.append(dict(index=z['index'],isolation=z['isolation'],charts=row['charts'],signs=row['signs'],outer=pent[(i-step)%5]))
    points,check=exact_second(faces)
    bank=[('prior exact quotient', {int(i):tuple(map(arb,p)) for i,p in r['points'].items()}) for r in former['rows']]
    bank+= [('second exact quotient',p) for p in points]
    matches=[]
    for rec in refs:
        ids=[]
        for j,(name,P) in enumerate(bank):
            t=match(P,m,rec)
            if t is not None:ids.append([name,j,t])
        if not ids:raise ArithmeticError('Unmatched boundary root')
        matches.append(dict(index=rec['index'],exact_support_distance=0,matches=ids))
    out=dict(scope='Two signed isolated disk coordinate pairs from the numerical survey are exactly on 6=10; this does not classify the whole boundary.',
        faces_sha256=digest(case),source_sha256=digest(a.extra.read_bytes()),known_quotient_sha256=digest(a.prior.read_bytes()),new_exact_quotient=check,results=matches)
    with a.out.open('x') as f:json.dump(out,f,indent=2)
    print(check,matches)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('input','starts','extra','prior','out'):p.add_argument(k,type=Path)
    with ctx.workprec(200):main(p.parse_args())
