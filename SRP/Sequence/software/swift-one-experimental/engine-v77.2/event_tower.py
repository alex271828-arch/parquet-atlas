"""Exceptional parameters of a single quadratic walk.

Use T.element(c) for coefficients (including T.element(t)), then the usual
arithmetic, T.root, T.require_zero and T.require_nonzero. Division is guarded
even when its result cancels. The mask counts complex sign words, with
multiplicity. A dead mask ends the symbolic walk, but every recorded real
root and the chart boundary still need original, undivided reconstruction.

See research/srp_swift_completion.tex, Sections 2 and 3.
"""
from flint import fmpz_poly
from sympy.polys.domains import QQ

from one_parameter.tower import Element, Tower
from rational_elimination import rational_norm, squarefree


class EventTower(Tower):
    def __init__(self, F, t, K, deadline=float('inf')):
        super().__init__(F, t, deadline, max_degree=None, max_terms=None, max_roots=None)
        self.K = K
        self._zero = self.element(0)
        self._one = self.element(1)
        self.mask = self._one
        self._pending_radicands = []
        self._projected = set()
        self._cover = fmpz_poly([1])

    def _record(self, polynomial):
        if polynomial.degree() > 0:
            self.poles.setdefault(str(polynomial), polynomial)

    def element(self, c=0):
        if isinstance(c, Element):
            if c.T is not self:
                raise ValueError('Different event towers')
            return c
        f = super().element(c)
        # All other coefficient arithmetic is addition and multiplication,
        # except the scalar reciprocals registered in _project below.
        if f:
            self._record(f.c[0].denom)
        return f

    def root(self, radicand):
        """Adjoin both signs. Their real-domain cuts can wait until needed."""
        d = self.element(radicand)
        self._pending_radicands.append(d)
        return super().root(d)

    def _split_norm(self, f):
        k = max(f.c).bit_length()-1
        a, b = f.split(k)
        return a, a*a - self.relations[k]*(b*b)

    def _scalar_cuts(self, q):
        self._record(q.numer)
        self._record(q.denom)

    def _cuts(self, f):
        """Collect cuts and return whether the ordinary norm is nonzero."""
        if not f:
            return False
        if max(f.c) == 0:
            self._scalar_cuts(f.c[0])
            return True
        a, n = self._split_norm(f)
        if self._cuts(n):
            return True
        # On a sheet where n=0, the two possibilities are f=0 and f=2a.
        self._cuts(a)
        return False

    def cut(self, f):
        """Make the sign of f constant on each continuous real branch."""
        self._cuts(self.element(f))

    def _project(self, f, inverse):
        """Return (J(f) if requested, epsilon(f)), interpreted pointwise."""
        if not f:
            return self._zero, self._zero
        if max(f.c) == 0:
            q = f.c[0]
            self._scalar_cuts(q)
            return (self.element(self.F.one/q) if inverse else None), self._one
        a, n = self._split_norm(f)
        jn, en = self._project(n, inverse)
        first = (2*a-f)*jn if inverse else None
        if en is self._one:
            return first, en
        ja, ea = self._project(2*a, True)
        if ea is self._zero:
            return first, en
        # Where n=0, f*(f-2a)=0. This correction is one exactly where
        # the norm vanished but f did not. No field assumption is used.
        correction = (self._one-en)*f*ja
        return (first + correction*ja if inverse else None), en + correction

    def j(self, f):
        """Pointwise reciprocal, zero at zero. No nonvanishing constraint."""
        return self._project(self.element(f), True)[0]

    def guarded_inverse(self, f):
        """Element.inverse hook. A forbidden denominator can kill all sheets."""
        reciprocal, nonzero = self._project(self.element(f), True)
        self._intersect(nonzero)
        return reciprocal

    def _intersect(self, condition):
        if condition is not self._one:
            self.mask = self.mask * condition
        return self.alive

    def require_nonzero(self, f):
        """Restrict the joint mask to sheets with f != 0."""
        return self._intersect(self._project(self.element(f), False)[1])

    def require_zero(self, f):
        """Restrict the joint mask to sheets with f = 0."""
        f = self.element(f)
        if not f or not self.alive:
            return self.alive
        value = self.norm(f)
        if value:
            # A nonzero scalar norm already gives the entire necessary
            # finite cover. No reciprocal or branch indicator is needed.
            self._scalar_cuts(value)
            self.mask = self._zero
            return False
        nonzero = self._project(f, False)[1]
        return self._intersect(self._one-nonzero)

    @property
    def alive(self):
        # The empty monomial is the average over all complex sign choices,
        # even if some coincide. Other coefficients can contain nilpotents.
        return bool(self.mask.c.get(0))

    @property
    def count(self):
        """Number of surviving complex sign words, counting double roots twice."""
        if not self.alive:
            return 0
        size = 1 << len(self.relations)
        value = self.mask.c[0]*size
        if value.numer.degree() or value.denom.degree():
            raise ArithmeticError('Nonconstant sign count')
        n = next(iter(value.numer.items()))[1]
        d = next(iter(value.denom.items()))[1]
        k = int(QQ.convert(self.K.quo(n, d), self.K))
        if not 0 < k <= size or value-self.F(k):
            raise ArithmeticError('Invalid sign count')
        return k

    def polynomial(self):
        """Squarefree rational cover of the finite events seen so far.

        Only a surviving generic sheet needs real radicand signs. Earlier
        projected factors are retained if more conditions arrive later.
        """
        if self.alive:
            for d in self._pending_radicands:
                self.cut(d)
        self._pending_radicands.clear()
        for key, p in self.poles.items():
            if key in self._projected:
                continue
            self.check()
            raw, _ = rational_norm(p, self.K)
            factor = squarefree(raw)
            self._cover *= factor // self._cover.gcd(factor)
            self._projected.add(key)
        return fmpz_poly(self._cover)

    def real_roots(self):
        """Sorted distinct real candidates, possibly including field conjugates."""
        from one_parameter.roots_exact import real_roots
        return real_roots(self.polynomial(), self.deadline)
