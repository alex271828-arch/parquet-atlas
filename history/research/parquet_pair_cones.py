"""Exact opening cones and surface areas for family 3, types 4208103/4.

Run with Python 3.10+ and SymPy. No input files. A face f of the original
icosahedron has three old sides, one on each vertex pentagon. They have
lengths t_f + z_e for opposite edges e, with z_e = 0 at closed contacts.
When all three edges open we subtract one common offset so that t_f is
again their minimum on the solution space. This parametrization follows
from closing an equiangular hexagon with alternating old and opening sides,
allowing opening sides of length zero.
"""
from itertools import combinations

from sympy import Matrix, QQ, expand, sqrt, symbols
from sympy.polys.matrices import DomainMatrix


PHI = (1 + sqrt(5)) / 2
K = QQ.algebraic_field(sqrt(5))
FACES = "012 017 026 056 057 128 137 138 246 248 37B 389 39B 46A 489 49A 56A 57B 5AB 9AB".split()
NEAR = ("01", "02", "12")
FAR = ("05", "13", "24")
T = dict(zip(FACES, symbols("t0:20")))
Z = symbols("z")
Z3 = symbols("z0:3")


def ring(v):
    """The five faces about v in cyclic order, with either orientation."""
    faces = [f for f in FACES if v in f]
    order = [faces.pop()]
    while faces:
        f = next(f for f in faces if len(set(f) & set(order[-1])) == 2)
        order.append(f)
        faces.remove(f)
    assert len(order) == 5 and len(set(order[0]) & set(order[-1])) == 2
    return order


def model(openings, lengths):
    """Produce pentagon equations and areas in units of sin(72 degrees)."""
    z = dict(zip(openings, lengths))
    # Powers of a primitive fifth root in the real basis (1, zeta).
    c = PHI - 1
    directions = ((1, 0), (0, 1), (-1, c), (-c, -c), (c, -1))
    equations = []
    area = 0
    for v in "0123456789AB":
        sides = []
        for f in ring(v):
            offset = lengths[0] if f == "012" and openings == NEAR else 0
            sides.append(T[f] + z.get(f.replace(v, ""), 0) - offset)
        x = y = 0
        for s, (u, w) in zip(sides, directions):
            area += (x*w - y*u)*s/2
            x, y = x + s*u, y + s*w
        equations.extend((expand(x), expand(y)))
    return equations, expand(area)


def rank(equations, variables):
    rows = Matrix(equations).jacobian(variables)
    return DomainMatrix.from_Matrix(rows).convert_to(K).rank()


def remnant_area(openings, z):
    """Area in units of sqrt(3)/4, by subtracting equilateral corners."""
    area = 0
    for f, t in T.items():
        count = sum(a+b in openings for a, b in combinations(f, 2))
        assert count in (0, 1, 3)
        if count == 0:
            area += t**2
        elif count == 1:
            area += (t + z)**2 - z**2
        else:
            area += (t + 2*z)**2 - 3*z**2
    return expand(area)


def verify():
    # First allow three independent opening lengths in each system.
    equal = [Z3[0] - Z3[i] for i in (1, 2)]
    for edges in (NEAR, FAR):
        rows, _ = model(edges, Z3)
        variables = [*T.values(), *Z3]
        assert rank(rows, variables) == rank(rows + equal, variables) == 18

    left, area_left = model(NEAR, (Z,)*3)
    right, area_right = model(FAR, (PHI*Z,)*3)
    assert all(expand(a - b) == 0 for a, b in zip(left, right))
    variables = [*T.values(), Z]
    assert rank(left, variables) == 16
    assert rank(left + [Z], variables) == 17
    assert all(a.subs({Z: 0, **dict.fromkeys(T.values(), 1)}) == 0 for a in left)
    print("Ranks 18/23 before equalizing openings, 16/21 after.")
    print("The common cone has dimension 5, its zero-opening face dimension 4.")

    # X is the original triangular face, Y its three neighbors, W the next six.
    X = T["012"]
    Y = sum(T[f] for f in ("017", "026", "128"))
    W = sum(T[f] for f in ("056", "057", "137", "138", "246", "248"))
    # Dot the three pentagon equations at 0,1,2 with their directions at 012.
    relation = PHI*W - 6*X - 2*(PHI - 1)*Y
    assert rank(left + [relation], variables) == 16

    # A central side gets shorter by Z. Extending its neighbors by phi*Z
    # adds a trapezoid of height phi*Z*sin(72 degrees) to the pentagon.
    p_delta = PHI*Z*(Y + 3*Z/2)
    assert expand(area_right - area_left - p_delta) == 0
    r_delta = remnant_area(FAR, PHI*Z) - remnant_area(NEAR, Z)
    reduced = Z*(8*X + (4*PHI - 6)*Y - Z)
    assert expand(r_delta - reduced - 2*Z*relation) == 0

    # The aggregate coefficient of Z^2 is positive, even though the
    # contribution of the triangular remnants to that coefficient is negative.
    sine = sqrt(10 + 2*sqrt(5))/4
    assert 4*PHI - 6 > 0 and 3*PHI*sine/2 - sqrt(3)/4 > 0
    print("Area(4208104) - Area(4208103), with z = opening of 4208103:")
    print("phi*sin(72 deg)*z*(Y + 3*z/2) + sqrt(3)/4*z*(8*X + (4*phi-6)*Y - z)")
    print("The areas agree at z=0. Type 4208104 has strictly larger area for z>0.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the equations.")
    verify()
