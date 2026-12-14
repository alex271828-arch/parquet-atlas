"""Endpoint bounds for contacts_strip.tex. No catalogue input."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'forced'))
from pent_checks import A, X, Y, arb, b, c, d, f, quad, s

if not __debug__:
    raise RuntimeError('Enable assertions')


def Q(word, a, i=1):
    sectors = tuple(180 - 360 // int(j) for j in word)
    return quad(sectors, a)[i]


def h_R(a, q):
    return f * (s(a) * s(q) - c(a) * (1 + c(q)) / 2)


L = A(1 / arb(3).sqrt())
low = arb('10.813')
for word, bound in zip(('4363', '4336', '4335', '4353'), (39, 1, 15, 45)):
    assert Q(word, L) < bound
    assert Q(word, low) > 59
assert Q('4353', low) > 97
assert h_R(low, 59) < -arb(1) / 2

t = arb('8.66')
assert Q('4354', L) < t
assert b / 2 + f * d * c(t) > arb(1) / 2
for word in ('5363', '5336', '5335', '5353'):
    assert Q(word, t) > 50
assert Q('5353', t) > 113
assert A(arb(1) / 3) > 35 and A(-b / (2 * f * d)) > 35
assert Q('4633', 90) > 35
assert Q('6353', 50, -1) < 19
assert Q('4354', low) < Y
assert 37 < Y < 38 and 41 < X < 42
assert A(-3 * b / (2 * f * d)) < arb('55.76')
assert Q('5633', arb('55.76')) > 18
assert Q('6353', 18, -1) < 53
print('All terminal strip bounds checked.')

from pent_checks import J

t0 = Q('4354', 26)
assert 21 < t0 < 22
assert Q('5363', t0) < 33 and Q('5336', t0) < 33
assert Q('6353', X, -1) < arb('21.626')
assert Q('5353', t0) < 62 and Q('4353', 26) > 71
assert Q('4363', 26) > 57 and h_R(26, 33) < -arb(1)/2
assert Q('4354', 20) < 27 and b/2 + f*d*c(27) > arb(1)/2
assert J(22, 22) < -arb(1)/2
print('All middle pentagon bounds checked.')
