"""Certify local angle calculations for the symmetric 3,4,3 and 3,5,3 heptagon links.

Run under the project's Python 3.10 with python-flint.
"""

from itertools import combinations_with_replacement

from flint import ctx

from parquet_hendecagon_outer import (
    checked, degrees_from_cosine, trapezoid_gap, triangle_gap, triangle_ray,
)
from parquet_mixed_chains import quad_step, trig


def sector_folds(k, exact):
    """Cosines on the basal 3 edges and their two possible rising edges."""
    cf, sf = trig(7, exact)
    c3, s3 = trig(3, exact)
    ck, sk = trig(k, exact)
    diagonal = c3 - ((1 - cf) * (1 - ck)).sqrt()
    basal = (diagonal - cf * c3) / (sf * s3)
    initial = (basal, (1 - basal**2).sqrt())
    middle = quad_step(7, (3, 3, k), initial, exact)
    assert middle is not None
    if exact:
        assert quad_step(7, (k, 3, 3), middle, True) == initial
        assert quad_step(7, (3, k, 3), initial, True) == initial
    monomer = (diagonal - c3 * ck) / (s3 * sk)
    dot = cf * ck + sf * sk * middle[0]
    md_3 = (dot - c3**2) / s3**2
    return basal, monomer, md_3


def check_component(k, fold_windows, trapezoid_windows, triangle_windows):
    basal, m, d = sector_folds(k, False)
    for name, fold, window in zip(("base", "rising M", "rising D"), (basal, m, d), fold_windows):
        print(name, checked(degrees_from_cosine(fold), *window))
    ends = {f"M{k}": (k, m), "D3": (3, d), "D6": (6, d)}
    for (end, args), window in zip(ends.items(), trapezoid_windows):
        print("trapezoid", end, checked(trapezoid_gap(*args), *window))
    for ((left, a), (right, b)), window in zip(combinations_with_replacement(ends.items(), 2), triangle_windows):
        print("triangle", left, right, checked(triangle_gap(*a, *b), *window))
    _, m_exact, d_exact = sector_folds(k, True)
    left = triangle_ray(k, m_exact, 1, exact=True)
    right = triangle_ray(3, d_exact, -1, exact=True)
    assert sum(a * b for a, b in zip(left, right)) == trig(7, True)[0]
    print(f"The M{k}-D3 join spans exactly a 7-sector.")


def main():
    ctx.prec = 160
    check_component(
        4,
        [(133, 134), (153, 154), (160, 161)],
        [(140, 141), (163, 164), (117, 118)],
        [(101, 102), (128, 129), (81, 82), (146, 147), (112, 113), (54, 55)],
    )
    check_component(
        5,
        [(162, 163), (167, 168), (172, 173)],
        [(130, 131), (173, 174), (119, 120)],
        [(80, 81), (128, 129), (70, 71), (166, 167), (118, 119), (59, 60)],
    )


if __name__ == "__main__":
    main()
