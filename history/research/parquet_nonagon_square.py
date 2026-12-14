"""Certify the middle-rectangle obstruction at a nonagonal (3,4,3) corner.

Run with the project's Python 3.10 and python-flint. The neighboring
two-corner blocks have words (3,3,4),(4,3,3). Both transfers are tested
at the actual nonagonal symmetric (3,4,3) fold.
"""
from flint import ctx
from parquet_hendecagon_outer import checked, degrees_from_cosine, trapezoid_gap, triangle_gap, triangle_ray
from parquet_mixed_chains import quad_step, trig


def nonagon_folds(exact):
    c, s = trig(9, exact)
    c3, s3 = trig(3, exact)
    diagonal = c3 - (1 - c).sqrt()
    x = (diagonal - c*c3) / (s*s3)
    incoming = (x, (1 - x*x).sqrt())
    monomer = quad_step(9, (3,4,3), incoming, exact)
    dimer = quad_step(9, (3,3,4), incoming, exact)
    assert monomer is not None and dimer is not None
    if exact:
        assert monomer == incoming
        assert quad_step(9, (4,3,3), dimer, True) == incoming
    # Along the ascending edge of the basal triangle, the angle between
    # the other two rays has cosine equal to the corresponding link diagonal.
    gm = diagonal / s3
    gd = (s * dimer[0] - c3*c3) / (s3*s3)
    return x, gm, gd


def main():
    ctx.prec = 160
    base, m, d = nonagon_folds(False)
    print("Basal fold", checked(degrees_from_cosine(base),143,144))
    print("Rising M and D folds", checked(degrees_from_cosine(m),163,164),
          checked(degrees_from_cosine(d),167,168))
    # A trapezoid beside the middle rectangle has sectors (6,4) at the far
    # end. After these, the maximum pair strictly below 150 deg is (3,3);
    # the single equiangular sectors also skip the interval (145,146).
    print("Z beside middle rectangle", checked(trapezoid_gap(4,m),145,146))
    tests = [
        ("T with M4,M4",4,m,4,m,111,112),
        ("T with M4,D6",4,m,6,d,86,87),
        ("T with M4,D3",4,m,3,d,139,141),
        ("T with D3,D3",3,d,3,d,158,159),
    ]
    for label,k1,g1,k2,g2,lo,hi in tests:
        print(label, checked(triangle_gap(k1,g1,k2,g2),lo,hi))
    _, em, ed = nonagon_folds(True)
    left = triangle_ray(4, em, 1, exact=True)
    right = triangle_ray(3, ed, -1, exact=True)
    assert sum(a*b for a,b in zip(left,right)) == trig(9,True)[0]
    print("At both upper corners of the middle rectangle a single 9-sector is forced.")
    print("The fourth corner would have sectors totalling at least 90 + 140 + 140 = 370 degrees.")


if __name__ == "__main__":
    main()
