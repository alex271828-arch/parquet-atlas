"""Four candidates for the coarsenings left after removing the four infinite series.

Uses only the face-to-darts canonicalizer. No global census inputs.
"""
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
canonical = run_path(str(ROOT / 'models/polygons.py'))['canonical']

F = (5, 30, 6, 6, 30, 30, 6, 6, 30)
ELEVEN = (6,) + (12,) * 10


def prism(word):
    """The bases have the indicated exterior turns, in fractions 1/k."""
    n = len(word)
    faces = [[(i + b, k) for i, k in enumerate(word)] for b in (0, n)]
    for i in range(n):
        j = (i + 1) % n
        faces.append([(v, 4) for v in (i, j, j + n, i + n)])
    return canonical(faces)


def strip(n):
    """Alternate lower and upper long edges. Delete the first upper side."""
    assert n in (3, 6)
    m = 2*n
    bottom = list(range(m))
    top = [m, *range(m, 2*m-1)]
    faces = [[(v, m) for v in bottom],
             [(v, n if v == m else m) for v in top[1:]]]
    for i in range(m):
        j = (i + 1) % m
        if i == 0:
            faces.append([(bottom[i], 3), (bottom[j], 3), (top[i], 3)])
        else:
            labels = (3, 3, 6, 6) if i % 2 == 0 else (6, 6, 3, 3)
            faces.append(list(zip((bottom[i], bottom[j], top[j], top[i]), labels)))
    return canonical(faces)


def models():
    """Compare each candidate with the other fans outside the infinite series."""
    yield 'prism-F', prism(F)
    yield 'prism-11', prism(ELEVEN)
    for n in (3, 6):
        yield f'strip-{n}', strip(n)


def check():
    def directions(word, offset=0):
        ans = set()
        t = offset
        for k in word:
            assert 30 % k == 0
            ans.add(t % 30)
            t += 30 // k
        assert t == offset + 30
        return ans

    subwords = [(5, 30, 3, 30, 30, 3, 30),
                (3, 30, 30, 6, 6, 30, 5, 30),
                (3, 30, 5, 5, 5, 30),
                (6, 6, 30, 5, 5, 5, 30)]
    for word, offset in zip(subwords, (0, 7, 7, 7)):
        assert directions(word, offset) < directions(F)
    rings = run_path(str(ROOT / 'core/maps.py'))['rings']
    for (name, c), count in zip(models(), (18, 22, 11, 23)):
        k, nxt, opp = zip(*c)
        assert all(sum(Fraction(1, k[d]) for d in r) == 1 for r in rings(nxt))
        vertices = list(rings([nxt[e] for e in opp]))
        assert len(vertices) == count
        assert all(sum(1-2*Fraction(1, k[d]) for d in v) < 2 for v in vertices)
