"""Verify high-degree square-frame poses in the field of squared heights.

Write a point as (x,y,r*sqrt(H)) where H is the squared height of one
off-plane vertex. The weight H enters distances, while the positive common
factor sqrt(H) drops out of orientation signs. All conversions are checked
against the original qqbar coordinates before Tor uses the field.
"""

from contextvars import ContextVar
from functools import wraps
import re

from flint import arb, fmpq_poly, ctx
from geo_lib import field
from geo_lib.algebraic import arb_of
import roots


_active = ContextVar("height_field_isolator", default=None)
_installed = False


class _Field(field.Field):
    def __init__(self, generator, modulus, rows, height):
        super().__init__(generator, rows, (1, 1, height))
        self.modulus = modulus

    def value(self, f):
        # Equal squared distances share one cached exact evaluation.
        return super().value(f % self.modulus)


def _build(points, chords):
    squared = [[x, y, z * z] for x, y, z in points]
    scalars = {v.text(): v for row in squared for v in row}
    degree = max(v.degree() for v in scalars.values())
    if degree > 20 or any(degree % v.degree() for v in scalars.values()):
        return None
    g = min((v for v in scalars.values() if v.degree() == degree), key=lambda v: len(v.text()))
    match = re.fullmatch(r"PolynomialRootIndexed\(List\(([-0-9, ]+)\), *[0-9]+\)", g.text())
    if not match:
        return None
    modulus = fmpq_poly([int(x) for x in match[1].split(",")])
    if modulus.degree() != degree or field.evaluate(g, modulus):
        return None
    values = {}
    for key, v in scalars.items():
        p = field.express(g, v)
        if p is None:
            return None
        values[key] = p
    rows = [[values[v.text()] for v in row] for row in squared]
    signs = [z.sign() for _, _, z in points]
    start = next(i for i, s in enumerate(signs) if s)
    H = rows[start][2]
    ratios = [None if s else fmpq_poly() for s in signs]
    ratios[start] = fmpq_poly([signs[start]])
    ball = arb_of(g)

    def sign(p):
        value = arb(0)
        for c in reversed(p.coeffs()):
            value = value * ball + c
        return 1 if value > 0 else -1 if value < 0 else field.evaluate(g, p).sign()

    # A prescribed squared chord q gives a candidate 2*z_i*z_j. The
    # square and sign tests verify each ratio independently of the chord.
    # Tor still checks *all* chords, including those used for propagation.
    while any(r is None for r in ratios):
        progress = False
        for i, j, q in chords:
            if ratios[i] is None:
                i, j = j, i
            if not ratios[i] or ratios[j] is not None:
                continue
            length = 1 if q == 1 else 2 if q == 2 else None
            if length is None:
                continue
            x, y, h = rows[i]
            a, b, k = rows[j]
            product = (x - a) * (x - a) + (y - b) * (y - b) + h + k - length
            divisor = (2 * H * ratios[i]) % modulus
            gcd, inv, _ = divisor.xgcd(modulus)
            if not gcd.is_one():
                return None
            r = (product * inv) % modulus
            if (H * r * r - k) % modulus or sign(r) != signs[j]:
                return None
            ratios[j] = r
            progress = True
        if not progress:
            return None
    return _Field(g, modulus, [(x, y, r) for (x, y, _), r in zip(rows, ratios)], H)


def install():
    """Enable the optional representation without changing Tor on disk."""
    global _installed
    if _installed:
        return
    proposal = roots.Isolator._proposal
    coordinates = field.coordinates
    recover = roots._recover

    @wraps(proposal)
    def propose(self, x, degree, bits):
        token = _active.set(self)
        try:
            if bits >= 124 and len(self.fixed) == 4:
                import strip

                candidate = strip.proposal(self, x)
                if candidate is not None:
                    return candidate
            if len(self.fixed) == 4 and bits >= 124:
                with ctx.workprec(12500):
                    choice = self._selection([float(v.mid()) for v in x])
                    if choice is not None:
                        fine = x
                        for _ in range(3):
                            fine = self._contract(fine, choice)
                            if fine is None:
                                return None
                        return proposal(self, fine, 20, 480)
            return proposal(self, x, degree, bits)
        finally:
            _active.reset(token)

    @wraps(recover)
    def scalar(x, axis, y_scale, degree, bits, known):
        # Tor checks fresh Arb overlap on every hit. A hit is only a guess
        # until the exact full-pose and uniqueness tests have succeeded.
        iso = _active.get()
        if iso is not None and len(iso.fixed) == 4:
            known = iso.__dict__.setdefault("_height_guesses", {})
        return recover(x, axis, y_scale, degree, bits, known)

    @wraps(coordinates)
    def compressed(points, base_size):
        iso = _active.get()
        if iso is not None and base_size == 4 and any(z.degree() > 20 for _, _, z in points):
            result = _build(points, iso.chords)
            if result is not None:
                return result
        return coordinates(points, base_size)

    roots.Isolator._proposal = propose
    roots._recover = scalar
    field.coordinates = compressed
    _installed = True
