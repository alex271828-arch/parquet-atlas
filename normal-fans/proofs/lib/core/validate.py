"""Verify supplied angular fan inclusions using integer turns."""

from fractions import Fraction


def check(a, b, img):
    k, n, o = zip(*a["darts"])
    K, N, O = zip(*b["darts"])
    assert len(img) == len(k) and len(set(img)) == len(img)
    fid = {}
    for d in range(len(K)):
        j = d
        while j not in fid:
            fid[j] = d
            j = N[j]

    def walk(d, turn):
        for _ in range(len(K)):
            d = N[d]
            turn -= Fraction(1, K[d])
            if turn == 0:
                return d
            if turn < 0:
                return None
        raise AssertionError("incomplete orbit")

    D = range(len(k))
    assert all(walk(img[d], Fraction(1, k[n[d]])) == img[n[d]] for d in D) or all(
        walk(img[n[d]], Fraction(1, k[n[d]])) == img[d] for d in D
    )
    used = set()
    seen = set()
    for d in D:
        if d not in seen:
            j = d
            assert fid[img[d]] not in used
            used.add(fid[img[d]])
            while j not in seen:
                seen.add(j)
                assert fid[img[j]] == fid[img[d]]
                j = n[j]
    edges = set()
    for d in D:
        if d < o[d]:
            h = img[d]
            while True:
                assert h is not None and h not in edges
                edges.update([h, O[h]])
                h = O[h]
                if h == img[o[d]]:
                    break
                assert fid[h] not in used
                used.add(fid[h])
                h = walk(h, Fraction(1, 2))
    return True
