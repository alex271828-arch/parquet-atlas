"""Exact seven-pentagon witness. Coordinates lie in Q(phi) in a scaled basis."""
from collections import Counter
from sympy import QQ, sqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
g=(1+sqrt(5))/2
K=QQ.algebraic_field(g)
p=K.from_sympy(g)
one=K.one
zero=K.zero
# x, y / sin(36), z. In this basis only the y term needs a metric factor.
w=(3*one-p)/4
metric=(one,w,one)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(t,a): return tuple(t*x for x in a)
def sub(a,b): return add(a,mul(-1,b))
def dot(a,b): return sum((x*y*t for x,y,t in zip(a,b,metric)),zero)
def det(a,b,c):
    return sum((a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3)),zero)
def sign(x):
    # Exact comparison of a + b phi = (2a+b+b sqrt(5))/2 with zero.
    b,a=([QQ.zero,QQ.zero]+x.to_list())[-2:]
    t=2*a+b
    if t*b>=0: return (1 if t+b>0 else -1 if t+b<0 else 0)
    return (1 if t>0 else -1)*(1 if t*t>5*b*b else -1)
z=(zero,zero,one)
v=[(one,zero,zero)]
for _ in range(10):
    x,y,_=v[-1]
    v.append((x*p/2-w*y,x+y*p/2,zero))
assert v[-1]==v[0]
V={}
for i in range(5):
    e,f,h=v[2*i:2*i+3]
    V['U',i]=add(mul(2,e),z)
    V['V',i]=add(e,f)
    V['W',i]=add(f,h)
    V['O',i]=sub(mul(p,e),z)
    V['B',i]=sub(f,mul(p,z))
assert len(set(V.values()))==25
faces=[('55555',[(a,i) for i in range(5)]) for a in 'UB']
for i in range(5):
    j=(i+1)%5
    k=(i-1)%5
    faces.extend([
        ('3366',[('U',i),('U',j),('W',i),('V',i)]),
        ('3636',[('U',i),('V',i),('O',i),('W',k)]),
        ('55555',[('V',i),('W',i),('O',j),('B',i),('O',i)]),
        ('333',[('O',i),('B',i),('B',k)])])
cos={'3':one/2,'5':(one-p)/2,'6':-one/2}
edges=Counter()
stars={v:[] for v in V}
def side(a,b): return 2 if a[0]==b[0]=='U' else 1
for word,vs in faces:
    a,b,c=[V[t] for t in vs[:3]]
    signs={t:sign(det(sub(b,a),sub(c,a),sub(v,a))) for t,v in V.items()}
    assert {t for t,s in signs.items() if not s}==set(vs)
    assert len(set(signs.values()))==2
    for i,t in enumerate(vs):
        l,r=vs[i-1],vs[(i+1)%len(vs)]
        x,y=sub(V[l],V[t]),sub(V[r],V[t])
        assert dot(x,x)==4*w*side(l,t)**2
        assert dot(x,y)==4*w*side(l,t)*side(t,r)*cos[word[i]]
        # A strictly convex face cycle must have all other points on one
        # side of each edge. Check by a fourth point off the face plane.
        off=next(V[o] for o in V if o not in vs)
        assert len({sign(det(y,sub(V[o],V[t]),sub(off,V[t]))) for o in vs if o not in (t,r)}-{0})==1
        assert all(det(y,sub(V[o],V[t]),sub(off,V[t]))!=zero for o in vs if o not in (t,r))
        edges[tuple(sorted((t,r)))]+=1
        stars[t].append(word[i])
assert len(edges)==45 and set(edges.values())=={2}
assert Counter(''.join(sorted(row)) for row in stars.values())=={'3335':5,'3355':10,'566':10}
print('Seven-pentagon witness verified exactly. Vertices, edges, facets:',len(V),len(edges),len(faces))
