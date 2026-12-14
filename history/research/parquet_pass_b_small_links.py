"""Certified propagation of dihedral angles through convex spherical vertex links.

An edge ray gives a vertex of the spherical link. Five pairwise scalar
products among four rays determine the sixth: the cyclic order tells whether
the two remaining rays are on the same side of the known diagonal. Intervals
prove strict contradictions. Real algebraic arithmetic resolves zero signs,
in particular coplanar triples and non-strict dihedral angles.
"""
from functools import cache
from itertools import combinations

from flint import arb, ctx, fmpq
from flint.types._gr import gr_real_qqbar_ctx

from parquet_sixty_q27_core_geometry import CoreTopology

QQBAR = gr_real_qqbar_ctx.new()


@cache
def angle(label, exact):
    if not exact:
        return arb(fmpq(label-2, label)).sin_cos_pi()
    # Interior angles in the small-face pass.
    cosines = {3: QQBAR(1)/2, 4: QQBAR(0), 5: (1-QQBAR(5).sqrt())/4,
               6: -QQBAR(1)/2, 10: -(1+QQBAR(5).sqrt())/4}
    cosine = cosines[label]
    return (1-cosine*cosine).sqrt(), cosine


def pair(i, j):
    return (i, j) if i < j else (j, i)


@cache
def quadrangles(n):
    return [(a, b, p, q, 1 if (a < p < b) == (a < q < b) else -1)
            for a, b in combinations(range(n), 2)
            for p, q in combinations([i for i in range(n) if i not in (a, b)], 2)]


def make_expression_pool():
    """Intern simple derivations to share rigorous exact replays of ambiguous signs."""
    recipes = []
    values = []

    @cache
    def node(*recipe):
        i = len(recipes)
        recipes.append(recipe)
        values.append(evaluate(recipe, False))
        return i

    @cache
    def exact(i):
        return evaluate(recipes[i], True)

    def evaluate(recipe, use_exact):
        kind, *args = recipe
        get = exact if use_exact else values.__getitem__
        if kind == 'cos':
            return angle(args[0], use_exact)[1]
        if kind in ('fold', 'across'):
            v, a, b = args
            value = get(v)
            sa, ca = angle(a, use_exact)
            sb, cb = angle(b, use_exact)
            return (value-ca*cb)/(sa*sb) if kind == 'fold' else ca*cb + sa*sb*value
        if kind == 'slack':
            x = get(args[0])
            return 1-x*x
        if kind == 'height':
            d, ap, bp = map(get, args)
            u = bp-d*ap
            return 1-ap*ap-u*u/(1-d*d)
        d, ap, bp, aq, bq, hp, hq = map(get, args[:-1])
        sign = args[-1]
        return ap*aq + (bp-d*ap)*(bq-d*aq)/(1-d*d) + sign*(hp*hq).sqrt()

    @cache
    def sign(i):
        x = values[i]
        if x > 0:
            return 1
        if x < 0:
            return -1
        return QQBAR.cmp(exact(i), QQBAR(0))

    return node, values, sign


def dispatch(pool=None):
    """Return a predicate on canonical maps; one pool may be reused for a sweep."""
    if pool is None:
        ctx.prec = 160
        pool = make_expression_pool()
    node, values, sign = pool

    def check(code):
        t = CoreTopology(code)
        grams, ends, folds = [], {}, {}
        for v, star in enumerate(t.stars):
            n = len(star)
            grams.append({pair((i-1) % n, i): node('cos', t.label[d]) for i, d in enumerate(star)})
            for i, d in enumerate(star):
                ends[d] = (v, pair((i-1) % n, (i+1) % n),
                           *sorted((t.label[d], t.label[star[(i+1) % n]])))
        while True:
            changed = False
            for star, gram in zip(t.stars, grams):
                for a, b, p, q, orientation in quadrangles(len(star)):
                    indices = [pair(a, b), pair(a, p), pair(b, p), pair(a, q), pair(b, q)]
                    if any(index not in gram for index in indices):
                        continue
                    d, ap, bp, aq, bq = [gram[i] for i in indices]
                    if sign(node('slack', d)) <= 0:
                        return 'collinear edge rays'
                    h = node('height', d, ap, bp)
                    j = node('height', d, aq, bq)
                    if min(sign(h), sign(j)) <= 0:
                        return 'non-strict spherical triangle'
                    dst = node('complete', d, ap, bp, aq, bq, h, j, orientation)
                    edge = pair(p, q)
                    if edge in gram:
                        if not values[dst].overlaps(values[gram[edge]]):
                            return 'contradictory spherical quadrangle'
                    else:
                        gram[edge] = dst
                        changed = True
            for dart, (v, diagonal, a, b) in ends.items():
                edge = min(dart, t.twin[dart])
                gram = grams[v]
                if diagonal in gram:
                    fold = node('fold', gram[diagonal], a, b)
                    if sign(node('slack', fold)) <= 0:
                        return 'non-strict dihedral'
                    if edge in folds:
                        if not values[fold].overlaps(values[folds[edge]]):
                            return 'contradictory shared dihedral'
                    else:
                        folds[edge] = fold
                        changed = True
                elif edge in folds:
                    gram[diagonal] = node('across', folds[edge], a, b)
                    changed = True
            if not changed:
                return 'all folds determined' if 2*len(folds) == len(t.label) else 'some free folds'

    return check
