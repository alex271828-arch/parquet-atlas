"""Preliminary local restrictions for the finite parquet census."""

from fractions import Fraction


def initial_stars() -> tuple[tuple[int, ...], ...]:
    """List possible vertex angle words up to cyclic shift and reversal.

    Assume Pryakhin's bound of 60 on constant faces outside the four series.
    Every mixed label is also in this range. These are local candidates only.
    """
    # In units of pi, label k gives the spherical link side (k - 2) / k.
    angles = {k: Fraction(k - 2, k) for k in range(3, 61)}

    def extend(word, perimeter):
        # The longest side must be shorter than the rest of the link.
        # A failing prefix may still pass once another side is added.
        if len(word) >= 3 and 2 * angles[max(word)] < perimeter:
            if word == min(w[i:] + w[:i] for w in (word, word[::-1]) for i in range(len(word))):
                yield word

        # A proper vertex has positive defect. The angles increase with k
        # and are at least 1/3, so this visits every order and stops by degree 5.
        for k, angle in angles.items():
            if perimeter + angle >= 2:
                break
            yield from extend(word + (k,), perimeter + angle)

    return tuple(sorted(extend((), 0)))


def residual_signs():
    """Exact inequalities used in the large-face reduction after the early passes."""
    from flint import arb, ctx
    from b_surface import REAL, trig, c, fold_cosine
    from itertools import combinations_with_replacement

    signs = []

    def angle(k):
        return 1 - Fraction(2, k)

    def require(name, condition):
        if not condition:
            raise ArithmeticError(name)
        signs.append(name)

    def between(lo, x, hi):
        return REAL.gt(x, lo) and REAL.gt(hi, x)

    def upper_unit_edge(n, sin_half_high, sin_half_low):
        """Upper bound on squared chord between adjacent virtual apices.

        Arguments are sin(beta_high/2) and sin(beta_low/2). The height
        range uses the proved fold bound. The caller checks both endpoints
        of the low-radius interval, by convexity of the horizontal term.
        """
        cn, sn = trig(n, False)
        u = sin_half_high / sn
        v = sin_half_low / sn
        sin_t_squared = (1 + cn) / 2
        tan_t_squared = (1 + cn) / (1 - cn)
        height_range = (arb(3) / 4).sqrt() - ((3 - tan_t_squared) / 4).sqrt()
        return (u - v) ** 2 + 4 * u * v * sin_t_squared + height_range**2

    with ctx.workprec(160):
        half = REAL(1) / 2
        q_cos = c(5) + c(7)
        require(
            "heptagon slant and even pentagon cap",
            between(c(18), q_cos, c(16)) and REAL.gt(q_cos, c(22)),
        )
        limit = 2 - 2 * c(5)
        for n in (14, 18, 22):
            chord = REAL(3) / 4 + (half + 2 * c(n)) ** 2
            expected = between(2, chord, limit) if n == 14 else REAL.gt(chord, limit)
            require(f"{n}-rim mixed apex", expected)
            require(f"{n}-rim double obtuse sector gap", between(-half, c(n) + half, c(5)))
            m = n // 2
            f4, f5, full = fold_cosine(m, 3, 4), fold_cosine(m, 3, 5), fold_cosine(n, 3, 5)
            require(f"{m}- to {n}-section fold mismatch", between(f5, full, f4))
        require("monotonicity at the smallest section angle", REAL.gt(c(5) - c(3) * c(7), 0))
        require(
            "upper triangle chord at 18 and at 14",
            REAL.gt(2 * c(5) - c(9) - c(18), 1) and REAL.gt(2 * c(5) - c(9) - c(14), 1),
        )
        # cos(140 deg)=c(9), sin(70 deg)= -c(18), sin(84 deg)= -c(60).
        require(
            "140-degree virtual apex excludes mixed middle corners",
            REAL.gt(REAL(3) / 4 + (-2 * c(18) - half) ** 2, limit),
        )
        require(
            "q lies strictly between the 14-gon angle and 160 degrees", between(c(18), q_cos, c(14))
        )

        # Outward-rounded Arb intervals keep the high-degree radius expressions cheap.
        def cb(k):
            return trig(k, False)[0]

        sin_half_q = ((1 - cb(5) - cb(7)) / 2).sqrt()
        for description, h, upper_l, bounds in (
            (
                "a 168-degree maximum forces a minimum above 140 degrees",
                -cb(60),
                -cb(18),
                (".990", ".9993"),
            ),
            (
                "a maximum of q forces a minimum above 144 degrees",
                sin_half_q,
                trig(5, False)[1],
                (".968", ".990"),
            ),
        ):
            require(
                description,
                all(
                    upper_unit_edge(14, h, l) < arb(bound)
                    for l, bound in zip((-cb(14), upper_l), bounds)
                ),
            )

        # Every higher label fails with even the smallest possible second sector.
        n = 22
        require("cutoff for neighboring angle labels above 8", angle(3) + angle(9) >= 2 - angle(n))
        rim = {
            row
            for d in (2, 3)
            for row in combinations_with_replacement(range(3, 9), d)
            if angle(n) < sum(map(angle, row)) < 2 - angle(n)
        }
        require(
            "complete first-ring list at 22", rim == {(3, 5), (3, 6), (3, 7), (3, 8), (4, 4), (3, 3, 3)}
        )
        constant_labels = [j for j in range(3, 21) if j < 13 or j % 4 == 0]
        require(
            "twelve surviving constant labels",
            constant_labels == [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 20],
        )

    return signs
