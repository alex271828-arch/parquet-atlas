"""Outward-rounded endpoint checks for ends.tex."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'forced'))
from pent_checks import J, arb, Y, y, quad, z

if not __debug__:
    raise RuntimeError('Enable assertions')


def Q(word, a, i=1):
    return quad(tuple(180 - 360 // int(j) for j in word), a)[i]


def theta(a):
    return Q('4354', a)


a = arb("36.4")
assert theta(a) < y and Q("5363", theta(a), -1) > Y
assert Q("5353", theta(a)) > Y
assert Q("5363", 22, -1) > 27 and Q("5353", theta(26)) > 61
assert J(22, 27) < -arb(1)/2
assert Q("4363", a) > 48 and Q("5363", theta(a)) < 42
assert Q("5336", theta(a)) < 32 and Q("5336", 22, -1) > Y
for v in (61, 94):
    for r in (27, Y):
        assert J(v, r) > arb(1)/2+z(r)
for w in ('5353', '5363', '5633'):
    assert Q(w, 61, -1) < 27
lo = arb('34.5')
assert Q("4335", lo) > Q("5363", theta(lo))
assert Q("4335", lo, 2) > 47 and Q("4335", a, 2) < 49
assert Q("5335", 47, -1) < 50
assert Q("5353", 47) < 30
for w in ('5363', '5633'):
    assert Q(w, 47, -1) < 23
for v in (47, 49):
    for r in (23, Y):
        assert J(v, r) > arb(1)/2+z(r)
assert J(23, 23) < -arb(1)/2 and Q("5353", 23) > 23
print("Passed the terminal-face checks.")
