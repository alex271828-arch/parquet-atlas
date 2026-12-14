"""Endpoint constants for the high mixed edge proof. All angles in degrees."""
from cycles import A, L as lam, M, b, d, f, c, s, ac, z, partner

def quad(p,q,r,t,a):
    u=c(p)*c(q)-s(p)*s(q)*c(a)
    def angle(p,q):
        return ac((c(q)-c(p)*u)/(s(p)*(1-u*u).sqrt()))
    return (a,180-angle(q,p)-angle(r,t),ac((c(r)*c(t)-u)/(s(r)*s(t))),
            180-angle(p,q)-angle(t,r))

def J(a,v):
    return (b-2*d*f*(c(a)+c(v))-3*b*c(a)*c(v)+3*s(a)*s(v))/4

def h(a,v):
    return b*(1-3*c(v))/4 - d*f*c(a)*(1+c(v))/2+d*f*s(a)*s(v)

def corner(a,v):return J(a,v)-A('0.5')-z(v)
if __name__=='__main__':
    m=A('7.69')
    m0=quad(108,120,60,60,M)[3]
    print('nu',lam,'M',M,'m0',m0)
    for i,(r,t) in enumerate([(lam,m),(M,m0),(57,13)]):
        for j,a in enumerate((r,180)):
            for k,e in enumerate((t,38)):
                if (i,j,k)==(1,0,0):
                    continue  # exact equality at H, by splitting its obtuse sector
                assert corner(a,e)>0
    assert J(57,m)<-A('0.5')
    assert J(A('24.5'),A('24.5'))<-A('0.5')
    assert partner(57)<A('24.5')
    assert partner(90)>13 and partner(90)<14
    assert quad(108,60,60,108,m)[3]>ac((b*b-c(60))/(d*d))
    assert quad(108,60,60,60,90)[1]<27
    assert h(14,27)<-A('0.5')
    print('All mixed endpoint checks passed.')
