"""Direct angular bases for largest label n = 12, 16 or 20.

Use only the planar-section lemma in c20.tex and the angular primitives
in c20.py. Do not grow all PP closures, restore any faces, test any
openings or read any catalogues.

The rim star before replacing the collar by its section is 3333k, k=4,5.
No contraction, disappearing wheel or disappearing rectangle meets that
star. The large collar itself has no reduction. Reductions above the
section therefore preserve the seam and commute with replacing the collar
by C_(n/2). A cap panel meeting the rim at 33 remains T or Z since those
are the only words with this pair. Its alternating neighbour C_k persists.
Thus the same initial bracelets cover the reduced angular caps, even if
the uncut lengths of a reduced cap do not close. Their strict spherical
fans suffice for the edge walker.

After reduction a possible B must either be present or require at least
one inverse site. This elementary test alone leaves two candidates.
Their sufficiency is verified separately when developing the bases.
"""
from collections import Counter
from pathlib import Path
import sys

from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from c20 import (B, REAL, Invalid, Surface, bracelets, certify_realization,
                 cut_antiprism, fold_cosine, map_code, menu, options,
                 rotations, start, verify_geometry)
from census import CoreTopology, bevels, wheels
from parquet_layer_links import dot
from parquet_rim10_search_links import vector


def doubled_six(facets):
    """Reduction I is forced as soon as two opposite 66 sides meet."""
    seen = set()
    for f in facets:
        for j, b in enumerate(f.ring):
            if f.word[j-1] == f.word[j] == 6:
                a = f.ring[j-1]
                if (b, a) in seen:
                    return True
                seen.add((a, b))
    return False


def potential(t, code):
    """Necessary condition using only the unchanged base."""
    if any(tuple(t.label[d] for d in f) in rotations(B) for f in t.faces):
        return True
    for s in t.stars:
        w = tuple(t.label[d] for d in s)
        if w == (3,)*5 or (len(w) == 4 and w[0:2] == w[2:4] and 3 in w
                           and max(w) <= 5):
            return True
    return bool(bevels.sites(code))


def certify_base(s, cap, full, k):
    """Check the uncut base fan and every local model needed in its inverses.

    The spherical triangle k66 has two equal sides of cosine u and a
    third side of cosine v. Each alternating 3k3k cell is exactly two such
    triangles with their v sides identified. In the C20 base the five
    rhombus normals surround a regular 33333 apex. The unit north pole is
    strictly interior (positive sum) and makes five more 566 triangles.
    Each radial side now has another 566 triangle on its far side, so
    their union has the same alternating model. All five old and five
    new contacts thus admit the model diagonal.
    """
    fs = s.facets
    metric = certify_realization(fs)
    assert metric['status'] == 'realized'
    verify_geometry(metric, cap, fs[0].ring, full)
    u, v = -fold_cosine(6, k, 6), -fold_cosine(6, 6, k)
    stars = Counter()
    for p, rays in s.rays.items():
        if p in fs[0].ring:
            continue
        sect = [(f.word[f.ring.index(p)], vector(f.normal)) for f in fs if p in f.ring]
        word = tuple(sorted(label for label, _ in sect))
        stars[word] += 1
        if word == (3, 3, k, k):
            a, b = [r for label, r in sect if label == 3]
            assert dot(a, b) == v
            assert all(dot(r, m) == u for label, m in sect if label == k for r in (a, b))
        elif word == (5, 6, 6):
            a, b = [r for label, r in sect if label == 6]
            m, = [r for label, r in sect if label == 5]
            assert dot(a, b) == v and dot(a, m) == dot(b, m) == u
        else:
            assert k == 5 and word == (3,)*5
            normals = [r for _, r in sect]
            x, y, z = map(sum, zip(*normals))
            assert x == y == 0 and REAL.gt(z, 0)
            assert all(r[2] == u for r in normals)
            for q in rays.values():
                a, b = [vector(fs[s.halfedges[e][0]].normal) for e in ((p, q), (q, p))]
                assert dot(a, b) == v
    assert stars == ({(3, 3, 4, 4): 3} if k == 4 else
                     {(3, 3, 5, 5): 5, (5, 6, 6): 5, (3,)*5: 1})


def reduced_caps(n, k, reverse=False):
    words = menu(n)
    pending = [start(k, b) for b in bracelets(n//4)]
    found = {}
    while pending:
        facets = pending.pop()
        # Skip the temporary section, which is not part of the angular base.
        if doubled_six(facets[1:]):
            continue
        try:
            s = Surface(facets)
        except Invalid:
            continue
        if not s.starts:
            assert len(s.rays) - len(s.halfedges)//2 + len(facets) == 2
            cap = [(f.ring, f.word) for f in facets[1:]]
            full = cut_antiprism(cap, facets[0].ring)
            code = map_code(full, None)
            t = CoreTopology(code)
            if not wheels.wheels(t) and bevels.suppress(code) == code:
                found[code] = potential(t, code)
                if found[code]:
                    certify_base(s, cap, full, k)
            continue
        # Every finite endpoint gives a complete list of possible neighbours.
        edges = reversed(s.starts) if reverse else s.starts
        best = None
        for edge in edges:
            choices = options(s, edge, words)
            if choices is not None and (best is None or len(choices) < len(best[1])):
                best = edge, choices
                if not choices:
                    break
        if best is None:
            raise RuntimeError("Unresolved angular rim without a finite edge")
        edge, choices = best
        pending.extend(s.advance(edge, x) for x in choices)
    return found


def bases(check=False):
    """Return canonical (label, next, twin) tuples. Optionally reverse pivots."""
    out = set()
    with ctx.workprec(192):
        for n, k in ((12, 4), (16, 4), (20, 4), (20, 5)):
            caps = reduced_caps(n, k)
            if check:
                assert caps == reduced_caps(n, k, reverse=True)
                print(n, k, len(caps), sum(caps.values()))
            out.update(c for c, possible in caps.items() if possible)
    return out


if __name__ == "__main__":
    print("n k reduced potentially_B")
    print(Counter(max(c)[0] for c in bases(check=True)))
