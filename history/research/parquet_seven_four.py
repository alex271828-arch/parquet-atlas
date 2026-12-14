"""Certify all quadrivalent corner rings around a residual heptagon.

A positive symbol k is the one-corner block (3,k,3). A negative -k is the
two-corner block (3,3,k),(k,3,3). On each dyadic interval of the initial
fold cosine, all scalar operations on possible fold values are enclosed by
Arb. A surviving interval is tested against cap angles at every intervening
3/3 panel. No uniform side length for the base or its belt is assumed.
"""
from functools import cache
from itertools import combinations_with_replacement, product

from flint import arb, ctx, fmpq
from parquet_hendecagon_anchored import bracelet
from parquet_mixed_chains import Undecided, quad_step, trig


LABELS = (3, 4, 5, 6, 7, 8, 10, 12, 16, 20)
BLOCKS = (3, 4, 5, -4, -5)
ctx.prec = 128
CF, SF = trig(7, False)
C3, S3 = trig(3, False)
UNIT = arb(0, 1)


def turn(k):
    return fmpq(k-2, k)


def block_words(size):
    if size == 0:
        yield ()
    for k in BLOCKS:
        weight = 1 if k > 0 else 2
        if weight <= size:
            for tail in block_words(size-weight):
                yield (k,) + tail


@cache
def bounds(b, c):
    """Necessary bounds from the two spherical triangle inequalities.

    Around a proper link P,U,V,Q, the four side lengths are α3, αb, αc,
    α7. Then QU < αb + αc. Continuing PU through U to W with UW = αb
    gives QW > QV because UQ is interior to angle PUV. At P both cosine
    rules involve the incoming fold, giving respectively lo and hi.
    """
    cb, sb = trig(b, False)
    cc, sc = trig(c, False)
    lo = (cb*cc-sb*sc-CF*C3)/(SF*S3)
    hi = (cc-CF*(C3*cb-S3*sb))/(SF*(S3*cb+C3*sb))
    return lo.union(hi)


def intersect(x, y):
    return x.intersection(y) if x.overlaps(y) else None


def transfer(b, c, x):
    """Enclose outgoing cosine for (3,b,c). Convexity selects the minus root."""
    cb, _ = trig(b, False)
    cc, sc = trig(c, False)
    t = CF*C3+SF*S3*x
    ell = (C3-CF*t)/SF
    h = S3*(1-x*x).nonnegative_part().sqrt()
    p = (cb-t*cc)/sc
    norm = 1-t*t
    if not norm > 0:
        return UNIT
    discriminant = norm-p*p
    if discriminant < 0:
        return None
    z = (ell*p-h*discriminant.nonnegative_part().sqrt())/norm
    return intersect(z, UNIT)


@cache
def input_window(k):
    return bounds(k,3) if k > 0 else bounds(3,-k)


@cache
def joint_window(a,b):
    return intersect(input_window(a),input_window(b))


def orbit(word, start):
    """One interval pass. A dimer has identical exterior end folds."""
    x = start
    trail = ()
    seen = {trail: start}
    hinges = []
    for i,k in enumerate(word):
        window = joint_window(word[i-1], k)
        if window is None:
            return None
        x = intersect(x,window)
        if x is None:
            return None
        cb,sb = trig(abs(k),False)
        if k > 0:
            # Equal consecutive monomer transfers are inverses. A given
            # reduced prefix represents the very same fold even across dimers.
            seen[trail] = x
            trail = trail[:-1] if trail and trail[-1]==k else trail+(k,)
            z = seen.get(trail)
            if z is None:
                z = transfer(k,3,x)
            if z is None:
                return None
            # The diagonal cos α7 cos α3 + sin α7 sin α3 z also equals
            # cos α3 cos αk + sin α3 sin αk * left; reverse for right.
            scale = SF/sb
            shift = (CF-cb)*C3/(S3*sb)
            left, right = scale*z+shift, scale*x+shift
            x = z
        else:
            z = transfer(3,-k,x)
            if z is None:
                return None
            left = right = (CF*cb+SF*sb*z-C3*C3)/(S3*S3)
        left, right = intersect(left, UNIT), intersect(right,UNIT)
        if left is None or right is None:
            return None
        hinges.append((left,right))
    if not x.overlaps(start):
        return None
    return hinges


@cache
def gap_options(known):
    available = 2-sum(map(turn,known))
    singles = [arb(1)] + [trig(k,False)[0] for k in LABELS if turn(k)<available]
    sums = [sum(turn(k) for k in w) for w in combinations_with_replacement(LABELS,2)]
    # Strict positive curvature bounds the new fan sum by available.
    # Thus three or more new sectors already use the whole budget.
    # A gap made from one sector must match it exactly; with two sectors
    # the spherical triangle inequality bounds the gap by their sum.
    assert available <= 1
    cap = max((s for s in sums if s<available),default=None)
    return singles, None if cap is None else arb.cos_pi_fmpq(cap)


def can_fill(cosine, known):
    singles, cutoff = gap_options(known)
    return ((cutoff is not None and not cosine < cutoff) or
            any(cosine.overlaps(a) for a in singles))


def end_labels(block):
    return (block,) if block in (4,5) else (3,6)


def trapezoid_end(k, g):
    ck,sk = trig(k,False)
    return can_fill(-C3*ck+S3*sk*g, (6,k))


def apex_ray(k, g):
    ck,sk = trig(k,False)
    return (S3*ck+C3*sk*g, C3*ck-S3*sk*g, sk*(1-g*g).nonnegative_part().sqrt())


def panel_fits(k, j, g, h):
    """A basal 3/3 edge panel is an equilateral triangle or an acute-base Z.

    At a Z, compare the two separate outer corners. At a triangle use a
    frame bisecting its apex: its end rays have opposite second coordinates.
    The dot product gives the cosine of the remaining spherical gap.
    """
    a,b = end_labels(k), end_labels(j)
    if any(trapezoid_end(i,g) for i in a) and any(trapezoid_end(i,h) for i in b):
        return True
    for i,l in product(a,b):
        u,v = apex_ray(i,g),apex_ray(l,h)
        gap = u[0]*v[0]-u[1]*v[1]+u[2]*v[2]
        if can_fill(gap,(3,i,l)):
            return True
    return False


def possible_interval(word, require_panels):
    # Re-root and reverse the cycle to reduce the depth of dependent
    # interval evaluations. These equivalent cyclic readings have the same closures.
    def cost(w):
        prefix=()
        worst=0
        for k in w:
            if k>0:
                prefix=prefix[:-1] if prefix and prefix[-1]==k else prefix+(k,)
                worst=max(worst,len(prefix))
        return (len(prefix),worst,float(input_window(w[0]).rad()))
    w=min((r[i:]+r[:i] for r in (word,word[::-1]) for i in range(len(word))),key=cost)
    stack = [(-1,1,0)]
    while stack:
        a,b,depth = stack.pop()
        x = arb(fmpq(a+b,2**(depth+1)), fmpq(b-a,2**(depth+1)))
        sl = orbit(w,x)
        if sl is None:
            continue
        if require_panels and not all(panel_fits(v,w[(i+1)%len(w)],sl[i][1],
                    sl[(i+1)%len(w)][0]) for i,v in enumerate(w)):
            continue
        # A short unresolved interval counts in favor of the word, never
        # against it. Every rejection excludes the entire closed cell.
        if depth == 32:
            return w, fmpq(a+b, 2**(depth+1))
        stack.extend([(2*a,a+b,depth+1),(a+b,2*b,depth+1)])
    return None


def proper_return(word, x):
    """Enclose the return on an entire interval, verifying strict convexity."""
    if not 1-x*x > 0:
        return None
    pair = x, (1-x*x).sqrt()
    trail = ()
    seen = {trail: pair}
    for k in word:
        state = (3,k,3) if k > 0 else (3,3,-k)
        result = quad_step(7,state,pair,False)
        if result is None:
            return None
        if k > 0:
            # The reduced word has the exact same continuous evaluation.
            trail = trail[:-1] if trail and trail[-1] == k else trail + (k,)
            pair = seen.setdefault(trail, result)
        # Reversing the same proper quadrilateral gives the second half of
        # each dimer and returns its input pair exactly.
    return pair[0]


def strict_witness(word, approximate):
    """Use the intermediate value theorem on an outward-rounded bracket."""
    for exponent in range(32, 9, -1):
        radius = fmpq(1, 2**exponent)
        lo,hi = arb(approximate-radius),arb(approximate+radius)
        try:
            image = proper_return(word,lo.union(hi))
            if image is None:
                continue
            left = proper_return(word,lo)-lo
            right = proper_return(word,hi)-hi
            if (left > 0 and right < 0) or (left < 0 and right > 0):
                return True
        except Undecided:
            continue
    return False


def main():
    words=sorted({bracelet(w) for w in block_words(7)})
    assert len(words)==612
    fold = []
    for w in words:
        maybe = possible_interval(w, False)
        if maybe is not None:
            assert strict_witness(*maybe), w
            fold.append(w)
    surviving=[w for w in fold if possible_interval(w, True)]
    print('Corner bracelets:',len(words))
    print('Strict cyclic folds:',len(fold))
    assert len(fold) == 37
    print('After outer panel checks:',surviving)
    assert set(surviving)=={(3,)*7,(-4,-4,-4,4),(-5,-5,-5,5)}


if __name__=='__main__':
    main()
