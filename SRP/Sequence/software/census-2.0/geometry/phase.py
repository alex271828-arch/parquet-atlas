"""Certified full-circle phase compatibility for valence-three to valence-five collars."""

from functools import lru_cache
from . import local_gram as iv


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def enclosing_rationals(low_num, low_den, high_num, high_den):
    return low_num * iv.S // low_den, -(-high_num * iv.S // high_den)


@lru_cache(maxsize=8)
def phase_bins(m):
    """Exactly enclose four rotations of the rational arc t=tan(phi/2), 0 <= t <= 1."""
    if not 1 <= m <= 128:
        raise ValueError("quadrant_bins must be between 1 and 128")
    bins = []
    for lo in range(m):
        hi = lo + 1
        dl, dh = m*m + lo*lo, m*m + hi*hi
        x = enclosing_rationals(m*m - hi*hi, dh, m*m - lo*lo, dl)
        z = enclosing_rationals(2*m*lo, dl, 2*m*hi, dh)
        for _ in range(4):
            bins.append((x, z))
            x, z = iv.neg(z), x
    return tuple(bins)


@lru_cache(maxsize=8192)
def transitions(word, m):
    """Each bit marks a possible outgoing folded edge-face state, enlarged by rounding."""
    bins = phase_bins(m)
    n, p, q = word[0], word[1], word[-1]
    interior, s = iv.trig(n)
    c = iv.neg(interior)
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    targets = [(iv.mul(sq, y), iv.mul(sq, w)) for y, w in bins]
    if len(word) == 4:
        allowed_dot = iv.cosine(word[2])
    elif len(word) == 5:
        cr, sr = iv.trig(word[2])
        cs, ss = iv.trig(word[3])
        centre, radius = iv.mul(cr, cs), iv.mul(sr, ss)
        allowed_dot = (centre[0] - radius[1], centre[1] + radius[1])
    masks = []
    for x, z in bins:
        spx = iv.mul(sp, x)
        u = iv.neg(iv.add(iv.mul(spx, s), iv.mul(cp, c)))
        v = iv.sub(iv.mul(spx, c), iv.mul(cp, s))
        h = iv.mul(sp, z)
        mask = 0
        if len(word) == 3:
            if overlaps(u, cq):
                for j, (y, w) in enumerate(targets):
                    if overlaps(v, y) and overlaps(h, w):
                        mask |= 1 << j
        else:
            first = iv.mul(u, cq)
            for j, (y, w) in enumerate(targets):
                dot = iv.add(first, iv.add(iv.mul(v, y), iv.mul(h, w)))
                if overlaps(dot, allowed_dot):
                    mask |= 1 << j
        masks.append(mask)
    return tuple(masks)


@lru_cache(maxsize=65536)
def advance(word, m, active):
    rows = transitions(word, m)
    following = 0
    while active:
        bit = active & -active
        following |= rows[bit.bit_length() - 1]
        active ^= bit
    return following


def closed_walk_possible(words, m):
    # Testing a rare trivalent constraint first often discards a bin at once.
    root = min(range(len(words)), key=lambda i: len(words[i]))
    ordered = words[root:] + words[:root]
    for i, active in enumerate(transitions(ordered[0], m)):
        for word in ordered[1:]:
            if not active:
                break
            active = advance(word, m, active)
        if active & (1 << i):
            return True
    return False
