"""Optional cross-checks for Section 3 of the SRP classification paper.

The proof in the paper does not depend on this program. Here an independent
interval calculation tests adjacent cap faces in a triangular collar, the
triangles next to a collar pentagon, and the radicals in the dodecagon case.
The geometric reductions to those local questions are given in the paper.

Run with Python 3.10+ and python-flint (tested with 0.9.0).
No catalogues, solver routines or precomputed tables are used.
"""
from flint import arb, ctx
from concurrent.futures import ProcessPoolExecutor
import os

ctx.prec = 128
pi = arb.pi()
phi = (1 + arb(5).sqrt()) / 2
h = arb(3).sqrt()/2
co = {j: -(2*pi/j).cos() for j in range(3, 13)}
co.update({0: arb(1), 3: arb(1)/2, 4: arb(0)})
ends = {3: (0,3,4,5), 4: (0,3), 5: (0,3)}


class Subdivide(Exception):
    pass


def positive(x):
    if not x > 0:
        raise Subdivide
    return x


def compatible(g, k, j, size, left, right):
    """Gram test for the cap face across one oriented rim edge."""
    c = co[size]
    a, b, d = 1-g*g, j-g*k, 1-k*k
    u, v, w = co[left]-c*g, co[right]+c*k, 1-c*c
    if a*w < u*u or d*w < v*v:
        return False
    if not ((a*d-b*b)*w - d*u*u + 2*b*u*v - a*v*v).contains(0):
        return False
    if size == 3 and left == right == 5:
        t = phi-1
        gap = 2 - 2*j + t*t + 2*t*(g-k)
        if not gap.contains(0) and not gap.contains(1):
            return False
    return True


class Collar:
    def __init__(self, n):
        self.n = n
        delta = 2*pi/n
        self.s, self.c = delta.sin(), delta.cos()
        self.m = (1+self.c)/(2*self.s)
        self.factors = [2*(1-(k*delta).cos()) for k in range(4)]

    def line(self, state):
        x, z = state
        r = self.m + x
        a, b = self.m-self.c*r, -z
        d = -self.s*r/2 - arb(1)/4
        return a, b, d, positive(a*a+b*b)

    def first(self, state):
        a, b, d, norm = self.line(state)
        disc = 3*norm/4 - d*d
        if disc < 0:
            return
        root = disc.nonnegative_part().sqrt()
        for v in root, -root:
            yield ((d*a-v*b)/norm, (d*b+v*a)/norm)

    def next(self, p, q):
        yield p
        a, b, d, norm = self.line(q)
        yield (2*d*a/norm-p[0], 2*d*b/norm-p[1])

    def distance2(self, p, q, step):
        x, z = p
        y, w = q
        return ((x-y)*(x-y)+(z-w)*(z-w)
                + (self.m+x)*(self.m+y)*self.factors[step])

    def products(self, p, q, r, t):
        g = 1 - self.distance2(p,r,2)/2
        k = self.distance2(q,t,2)/2 - 1
        j = (3 - 2*g + 2*k - self.distance2(p,t,3))/2
        return g, k, j

    def possible(self, phase):
        # Five consecutive meridian states, testing a triangle followed by
        # a pentagon. Their common rim vertex has state r. The two local
        # Gram tests use the first and last four states respectively.
        q = (h*phase.cos(), h*phase.sin())
        for r in self.first(q):
            for p in self.next(r,q):
                for t in self.next(q,r):
                    first = self.products(p,q,r,t)
                    if not any(compatible(*first,3,L,5) for L in ends[3]):
                        continue
                    for w in self.next(r,t):
                        second = self.products(q,r,t,w)
                        if any(compatible(*second,5,3,R) for R in ends[5]):
                            return True
        return False

    def triangular(self):
        # Closed dyadic subintervals of [0,pi]. Reflection supplies the rest.
        stack = [(0,0)]
        visited = depth = 0
        while stack:
            i, k = stack.pop()
            visited += 1
            depth = max(k,depth)
            angle = pi*arb(2*i+1,1)/(1<<(k+1))
            try:
                if not self.possible(angle):
                    continue
            except Subdivide:
                pass
            if k >= 32:
                raise ArithmeticError((self.n, i, k, 'unresolved triangular collar'))
            stack.extend(((2*i,k+1),(2*i+1,k+1)))
        return visited,depth

    def mixed(self):
        # Sector P T P is handled in the text. The two shoulders of each
        # pentagon have equal heights and lie on adjacent triangle meridians.
        r = phi/(2*self.s)
        z = positive(h*h-(r-self.m)**2).sqrt()
        B = r-self.m, z
        X = phi*(r*self.c-self.m), phi*z
        # P T T P. The two successive shoulders cannot be one unit apart.
        for other in (B, (B[0], -z)):
            if self.distance2(B,other,1).contains(1):
                raise ArithmeticError((self.n, 'PTTP'))
        # P T T T. The first shoulder has room only for a single face
        # of size 3..7, or two triangles. Allow the free rays to coincide.
        for A in self.first(B):
            g = 1-self.distance2(X,A,2)/2
            if any(g.overlaps(co[j]) for j in (0,3,4,5,6,7)):
                raise ArithmeticError((self.n, 'single shoulder sector'))
            for E in self.next(B,A):
                if any(compatible(*self.products(X,B,A,E),3,3,k) for k in ends[3]):
                    raise ArithmeticError((self.n, 'double shoulder sector'))


# Dodecagon. All tests enclose radicals, including the sphere intersections.
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def mul(t,a):
    return tuple(t*x for x in a)


def sub(a,b):
    return add(a,mul(-1,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mirror(a):
    return a[0], -a[1], a[2]


def spheres(a,b,c):
    d,e = sub(b,a),sub(c,a)
    l,m,n = dot(d,d), dot(e,e), dot(d,e)
    det = positive(l*m-n*n)
    u = mul(1/(2*det), add(mul(m*(l-n),d),mul(l*(m-n),e)))
    cross = tuple(d[i-2]*e[i-1] - d[i-1]*e[i-2] for i in range(3))
    normal = mul((positive(1-dot(u,u))/det).sqrt(),cross)
    return add(add(a,u),normal), sub(add(a,u),normal)


def floor1000(x):
    # Require strict bounds. In particular a bound ending at an integer fails.
    val = 1000*x
    lo = val.floor().unique_fmpz()
    if lo is None or not (val > lo and val < lo+1):
        raise ArithmeticError(('uncertain floor', x))
    return int(lo)


def dodecagon():
    t, r = phi-1, arb(3).sqrt()
    half = arb(1)/2
    L = (1+r/2, -half, arb(0))
    E = (r*t/2, -t/2, t.sqrt())
    U = add(L,E)
    X = add(L,mul(phi,mirror(E)))
    p,q = sub(X,U), (-half,-r/2,arb(0))
    w = {12:add(q,mul(r,p)), 3:add(mul(2,q),mul(r,p)), 4:add(mul(r,q),p)}
    cases = [(12,12),(12,3),(12,4),(3,3),(3,4),(4,4)]
    first = [floor1000(dot(w[i],mirror(w[j]))) for i,j in cases]
    if first != [427,854,739,781,408,45]:
        raise ArithmeticError(first)
    Y = add(X,w[4])
    Yp, Z = mirror(Y), add(Y,q)
    positive(dot(sub(Y,Yp),sub(Y,Yp))-1)
    second, last = [], []
    for A in spheres(X,Y,Yp):
        g = dot(q,sub(A,Y))
        second.append(floor1000(g))
        if co[12] < g and g < co[11]:
            continue
        if not (co[6] < g and g < co[5]):
            raise ArithmeticError(('angle at Y',g))
        choices = spheres(Y,Z,A)
        for B in choices:
            for Bp in choices:
                last.append(floor1000(dot(sub(B,A),sub(mirror(Bp),A))))
    if sorted(second) != [-853,-368] or sorted(set(last)) != [-867,-758,40]:
        raise ArithmeticError((second,last))
    return first, sorted(second), sorted(set(last))


def run(n):
    collar = Collar(n)
    collar.mixed()
    return (n, *collar.triangular())


if __name__ == '__main__':
    print('Dodecagon, floors of 1000 times the dot products:', *dodecagon())
    print(' n    intervals   depth')
    with ProcessPoolExecutor(max_workers=min(6,os.cpu_count() or 1)) as pool:
        rows = list(pool.map(run, range(12,30)))
    for n,count,depth in rows:
        print(f'{n:2} {count:12,} {depth:7}')
    print(f'{sum(c for _,c,_ in rows):,} intervals. All local checks passed.')
