"""The two explicit signed functions; arrays, Arb balls and Arb series share these formulas."""
import numpy as np
from flint import arb,arb_series

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(k,v):return tuple(k*x for x in v)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sqrt(x):return x.sqrt() if hasattr(x,'sqrt') else np.sqrt(x)
def dist(p,q):u=sub(p,q);return dot(u,u)
def trig(t,s):return s*(1-t*t)/(1+t*t),2*t/(1+t*t)
def ray(u,v,b,c,sg):
    g=dot(u,v);D=1-g*g
    H=(1-b*b)*(1-c*c)-(g-b*c)*(g-b*c)
    if b==c:foot=mul(b/(1+g),add(u,v))
    else:foot=mul(1/D,add(mul(b-g*c,u),mul(c-g*b,v)))
    return add(foot,mul(sg*sqrt(H)/D,cross(u,v)))
def evaluate(t,v,cs,signs,rational=False,geometry=False,disk=False):
    one=arb(1) if rational else 1.;half=one/2;ph=(one+sqrt(5*one))/2
    be=(1-ph)/2;st=sqrt(1-be*be);rt=sqrt(3*one)/2
    E=(one,0,0);F=(be,st,0);tc,ts=trig(t,cs[0]);vc,vs=trig(v,cs[1])
    X=(half,rt*tc,rt*ts);Y=sub(mul((half+be)/(1+half*be+rt*st*tc),add(X,F)),E)
    D=add(Y,mul(ph,X));Z=add(X,mul(ph,Y))
    A2=add(mul(ph,E),F);A8=add(E,mul(ph,F));mid=mul(half,add(E,X))
    B=sub(mul(1-vc,mid),mul(vs,cross(sub(X,E),mid)))
    U=add(E,ray(sub(A2,E),sub(B,E),half,half,signs[0]))
    Q=add(X,ray(sub(B,X),sub(D,X),half,half,signs[1]))
    R=add(B,ray(sub(Q,B),sub(U,B),be,half,signs[2]))
    O=add(R,mul(ph,sub(Q,B)));tip=add(Q,mul(ph,sub(R,B)))
    M=add(U,ray(sub(A2,U),sub(R,U),half,half,signs[3]))
    P=add(A2,ray(sub(M,A2),sub(A8,A2),half,half,signs[4]))
    T=add(R,ray(sub(M,R),sub(tip,R),half,half,signs[5]))
    if disk:
        if geometry:return dict(a2=A2,a8=A8,q11=Q,r3=R,o12=O,f13=tip,u0=U,m1=M,p4=P,p7=T,e5=E,x19=X,y18=Y,z25=Z,d26=D,p6=B)
        hinge=sub(T,P);left=sub(A8,P);right=sub(tip,T);p=dot(left,hinge);q=dot(right,hinge)
        c=(ph-1)/2;s2=1-c*c
        # L,R are unit by trilateration. Working expressions away from F=0 may
        # differ from normalized projections; the two equations agree on F=0.
        a=1-p*p;b=dot(left,right)-p*q;d=1-q*q
        k=1+2*c*p;h=1-2*c*q
        if len(signs)>=7:
            # Scaled line-circle equation. The true plane normal n resolves the
            # remaining hinge even when the two projected support rows coincide.
            triple=dot(cross(hinge,left),right)
            return dist(P,T)-1,k*b+signs[6]*sqrt(4*s2*a-k*k)*triple-a*h
        return dist(P,T)-1,4*s2*(a*d-b*b)-(d*k*k-2*b*k*h+a*h*h)
    H=add(Q,ray(sub(O,Q),sub(D,Q),half,half,signs[6]))
    h=sub(H,O);f=sub(tip,O);e=sub(Q,O)
    y=sub(mul((half+be)/(1+dot(h,f)),add(h,f)),e)
    p27=add(O,add(y,mul(ph,h)))
    p31=add(D,ray(sub(H,D),sub(Z,D),half,half,signs[7]))
    if geometry:return dict(a2=A2,a8=A8,q11=Q,r3=R,o12=O,f13=tip,u0=U,m1=M,p4=P,p7=T,p20=H,p21=add(O,y),p27=p27,p28=add(O,add(h,mul(ph,y))),p31=p31,e5=E,x19=X,z25=Z,d26=D,p6=B,y18=Y)
    return dist(P,T)-1,dist(p27,p31)-1
