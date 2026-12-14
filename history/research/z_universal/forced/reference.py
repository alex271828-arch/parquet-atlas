"""Reference equality D(M) = y in the appendix, using exact positive roots."""
from sympy import S, sqrt, simplify

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

g = sqrt(5)
b, t = (1-g)/4, S.Half
ds = sqrt(1-b*b)*sqrt(1-t*t)
X, Y, M = g/3, (1-b)/(2*ds), -b/(2*ds)  # cosines
y = (b/2 + (5+2*g)/10)/ds
assert simplify(y**2-(65+2*g)/75)==0 and y.is_positive

def adjacent(p,q,r,s,a,target):
    """Use cosines. The input fold lies between p and q, output between q and r."""
    v = simplify(p*q-sqrt(1-p*p)*sqrt(1-q*q)*a)
    l = simplify((p-q*v)/sqrt(1-q*q))
    h = simplify((s-r*v)/sqrt(1-r*r))
    left = simplify(target*(1-v*v)+l*h)
    assert left.is_positive and simplify(left**2-(1-v*v-l*l)*(1-v*v-h*h))==0
    return v

assert simplify(adjacent(-t,t,b,t,X,y) - (b*t-ds*Y))==0
assert simplify(adjacent(b,t,b,t,M,y)-b)==0
print('Reference equality D(M) = y verified exactly.')
