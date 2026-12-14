"""Certify outer-panel obstructions on the quadrivalent (11,3,3,4) belt.

Angles use alpha_k = pi - 2*pi/k. Run with Python 3.10 and python-flint.
The only possible join of blocks across a 3/3 edge is between a monomer
(3,4,3) and a dimer (3,3,4)(4,3,3). Consequently the cycle length would
be divisible by three. Every calculation uses enclosures of the actual
directions; the triangle used in the apex test is a true 3^3 facet.
"""

from itertools import combinations_with_replacement
from flint import arb, ctx, fmpq
from parquet_mixed_chains import trig as project_trig


def trig(k, exact=False):
    if exact:
        return project_trig(k, True)
    angle = fmpq(k - 2, k)
    return arb.cos_pi_fmpq(angle), arb.sin_pi_fmpq(angle)


def degrees_from_cosine(cosine):
    return cosine.acos() * 180 / arb.pi()


def quadrivalent_folds(exact=False):
    """Return cosines of the 3-panel's basal fold and its two possible slant folds."""
    c, s = trig(11, exact)
    c3, s3 = trig(3, exact)
    half = c3
    # In the symmetric monomer link the two outer rising rays U,V are
    # mirror images, at spherical distance pi/2. Hence their transverse
    # coordinates are +/- 1/sqrt(2). With original base rays u,v at
    # distance alpha_11 and u.U=1/2, we get y = v.U = u.V.
    y = half - (1 - c).sqrt()
    base_fold = (y - c * c3) / (s * s3)
    monomer_fold = y / s3

    # For the dimer end the other rising ray W lies at spherical distances
    # pi/2 from v and pi/3 from U. Resolve it in the basis U-yv, v x U.
    # Convexity puts W on the opposite side of the vU great circle from u.
    det = s * s3 * (1 - base_fold**2).sqrt()
    dot_u_w = (half * (c3 - y * c) - (1 - y**2 - half**2).sqrt() * det) / (1 - y**2)
    dimer_fold = (dot_u_w - c3**2) / s3**2
    return base_fold, monomer_fold, dimer_fold


def trapezoid_gap(k, fold):
    """Angle in degrees spanned by the two sectors 6,k at the far end."""
    c6, s6 = trig(6)
    ck, sk = trig(k)
    return degrees_from_cosine(c6 * ck + s6 * sk * fold)


def triangle_ray(k, fold, side, exact=False):
    """Far unit ray of the k-sector across one of the true triangle's two slants."""
    ck, sk = trig(k, exact)
    half, s3 = trig(3, exact)
    return (s3 * ck + half * sk * fold,
            side * (half * ck - s3 * sk * fold),
            sk * (1 - fold**2).sqrt())


def triangle_gap(k, left_fold, j, right_fold):
    left = triangle_ray(k, left_fold, +1)
    right = triangle_ray(j, right_fold, -1)
    return degrees_from_cosine(sum(a * b for a, b in zip(left, right)))


def checked(value, lo, hi):
    if not (value > lo and value < hi):
        raise ArithmeticError(f"Uncertified enclosure {lo} < {value} < {hi}")
    return f"({lo}, {hi})"


def main():
    ctx.prec = 160
    base, monomer, dimer = quadrivalent_folds()
    print("Basal fold", checked(degrees_from_cosine(base), 158, 159))
    print("Slant folds", checked(degrees_from_cosine(monomer), 171, 172),
          checked(degrees_from_cosine(dimer), 173, 174))
    ends = {"M4": (4, monomer), "D3": (3, dimer), "D6": (6, dimer)}
    z_ranges = [(148, 150), (174, 175), (119, 120)]
    for (label, args), window in zip(ends.items(), z_ranges):
        print("Z", label, checked(trapezoid_gap(*args), *window))
    t_ranges = [(117, 119), (147, 148), (89, 90),
                (169, 170), (119, 120), (59, 60)]
    for (left, right), window in zip(combinations_with_replacement(ends, 2), t_ranges):
        gap = triangle_gap(*ends[left], *ends[right])
        print("T", left, right, checked(gap, *window))
    _, m, d = quadrivalent_folds(exact=True)
    left = triangle_ray(4, m, +1, exact=True)
    right = triangle_ray(3, d, -1, exact=True)
    if sum(a * b for a, b in zip(left, right)) != trig(11, exact=True)[0]:
        raise ArithmeticError("Expected exact 11-sector at a mixed triangle join")
    print("T M4 D3 gives exactly the 11-sector")


if __name__ == "__main__":
    main()
