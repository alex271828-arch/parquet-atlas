"""Check the D5-D5 outer obstruction in the heptagon's symmetric M5/D5 belt.

All coordinates are unit edge directions, except the three mutually adjacent
vertices of a forced equilateral triangle, whose common side sets the scale.
The sign tests use outward-rounded real ball arithmetic with python-flint.
"""

from flint import arb, ctx

from parquet_hendecagon_outer import checked, degrees_from_cosine, triangle_gap, triangle_ray, trapezoid_gap
from parquet_mixed_chains import quad_step, trig


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(left, right):
    return tuple(left[(i+1)%3] * right[(i+2)%3] - left[(i+2)%3] * right[(i+1)%3]
                 for i in range(3))


def angle_window(name, cosine, low, high):
    print(name, checked(degrees_from_cosine(cosine), low, high))


def main():
    ctx.prec = 160
    c7, s7 = trig(7, False)
    c5, s5 = trig(5, False)
    c3, s3 = trig(3, False)
    e = c3 - ((1 - c7) * (1 - c5)).sqrt()
    x = (e - c7 * c3) / (s7 * s3)
    y = (1 - x*x).sqrt()
    dimer = quad_step(7, (3, 3, 5), (x, y), False)
    assert dimer is not None
    g = (c7*c5 + s7*s5*dimer[0] - c3*c3) / (s3*s3)
    pentagon_hinge = (e - c3*c5) / (s3*s5)

    # First check the available sectors at the common 3/3 basal panel.
    for label, bounds in [(3, (173, 174)), (6, (119, 120))]:
        print('Basal Z beside D5', label, checked(trapezoid_gap(label, g), *bounds))
    for i, j, bounds in [(3, 3, (166, 167)), (3, 6, (118, 119)), (6, 6, (59, 60))]:
        print('Basal triangle with D5 ends', i, j, checked(triangle_gap(i, g, j, g), *bounds))
    print('Middle Z beside pentagon', checked(trapezoid_gap(5, pentagon_hinge), 130, 131))

    # Apex X of the basal triangle is the origin; A and its reflection are
    # basal vertices, W and V the outer vertices of the two middle triangles.
    a = (s3, c3, arb(0))
    w = triangle_ray(3, g, 1)
    v = triangle_ray(3, g, -1)
    aw = tuple(wi-ai for wi, ai in zip(w, a))
    # The ray along the 7-gon from A into the basal pentagon. The wrong sign
    # would give an A-corner other than the pentagon's 108 degrees.
    basal = (-x*s7, -c7, y*s7)
    other = (basal[0], basal[1], -basal[2])
    angle_window('Discarded basal direction', dot(other, aw), 111, 112)
    assert dot(basal, aw).overlaps(c5)
    pent_ray = tuple(b-2*c5*u for b, u in zip(basal, aw))

    # H separates the forced 5- and 3-sectors at X, taking the 5 on side W.
    # Its unit direction obeys H.W=c5 and H.V=c3. Both solutions are tested.
    q = dot(w, v)
    scale_w = (c5 - q*c3) / (1 - q*q)
    scale_v = (c3 - q*c5) / (1 - q*q)
    proj = tuple(scale_w*wi + scale_v*vi for wi, vi in zip(w, v))
    perpendicular = cross(w, v)
    lift = ((1 - dot(proj, proj)) / dot(perpendicular, perpendicular)).sqrt()
    for sign, bounds in [(-1, (66, 67)), (1, (56, 57))]:
        h = tuple(p + sign*lift*n for p, n in zip(proj, perpendicular))
        cap_ray = tuple(hi - 2*c5*wi for hi, wi in zip(h, w))
        angle_window('Gap at 5/3/5 far corner', dot(pent_ray, cap_ray), *bounds)
    print('Neither gap can equal 0 or 60 degrees; a remaining sum below 84 permits no other closure.')


if __name__ == '__main__':
    main()
