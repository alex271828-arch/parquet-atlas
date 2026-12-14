"""Three-panel rim obstruction independent of the two floor corners of K.

The parameter y is the cosine on a 6--12 edge.  The two 120-degree vertices
have equal links (3,m,3); the two 150-degree vertices have links (3,3,3).
The argument tests every residual face word at both roof corners and allows
independent choices at the two eaves.  All interval tests are necessary.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product

from flint import ctx

from parquet_k_belts import FACE, RETIRED
from parquet_face_domains import get_catalogue
from parquet_hp_window import quad_domain
from parquet_layer_links import interval_outer_link
from parquet_mixed_chains import REAL
from parquet_octagon_33_rim import sector_menu
from parquet_octagon_44_roots import rational, root_ball
from parquet_octagon_55_windows import spoke_cosines

CAT = get_catalogue(RETIRED)
T, Z = (3,3,3), (3,3,6,6)
COVER = Fraction(-5,32), Fraction(5,32)
# A further floor obstruction can test these closed parameter windows.
WINDOWS = tuple((Fraction(a,10000), Fraction(b,10000)) for a,b in
                ((-1552,-1545),(-960,-948),(-790,-786),(-717,-712),
                 (-704,-700),(432,446)))


STRICT_WINDOWS = tuple((Fraction(a,10**8),Fraction(b,10**8)) for a,b in (
    (-9542870,-9542760),(-7880832,-7880819),(-7879384,-7879373),
    (-7149429,-7149410),(-7022297,-7022283),(4385312,4385386)))


def join(left, right):
    if left is None or right is None:
        return left != () and right != ()
    return any(CAT.admits_edge(a[2], b[0]) and a[3].overlaps(b[1])
               and (len(a)==5 or len(b)==5 or a[6].overlaps(b[5]))
               for a, b in product(left, right))


def free_tip(known_label, left_entry, right_entry):
    return any(interval_outer_link((a, known_label, b),
                                   (left_entry[3], right_entry[1])) is not False
               for a, b in product(CAT.neighbors(left_entry[2]),
                                   CAT.neighbors(right_entry[0])))


def two_tips(left_entry, interior, right_entry):
    # The exposed edge between the two free tips lies in one new face.
    # Propagate a bounded link menu at either endpoint to the other one.
    first, last = interior
    for a, b in product(CAT.neighbors(left_entry[2]), CAT.neighbors(right_entry[0])):
        left = sector_menu((a,first), (left_entry[3],))
        right = sector_menu((last,b), (right_entry[1],))
        if left is None and right is None:
            return True
        if left is None:
            if any(interval_outer_link((a,first,n), (left_entry[3],r[1])) is not False
                   for r in right for n in CAT.neighbors(r[0])):
                return True
        elif right is None:
            if any(interval_outer_link((n,last,b), (l[3],right_entry[1])) is not False
                   for l in left for n in CAT.neighbors(l[2])):
                return True
        elif join(left, right):
            return True
    return False


def through(word, left, right):
    interior = word[2:-1]
    if not interior:
        return join(left, right)
    if left == () or right == ():
        return False
    if left is None or right is None or len(interior)>2:
        return True
    if len(interior)==1:
        return any(free_tip(interior[0], a, b) for a,b in product(left,right))
    return any(two_tips(a,interior,b) for a,b in product(left,right))


def reversed_corner(word):
    return (word[0], *word[:0:-1])


def roof_candidates(y, m, triangle_corners=False):
    central, mixed = spoke_cosines(6, m, y)
    _, eave = spoke_cosines(12, 3, y)
    values = {'central': central, 'mixed': mixed, 'eave': eave}
    panels = CAT.edge_words(3,3)
    assert set(panels) == {T,Z}

    @cache
    def tips(a, panel, b, l, r):
        if panel == T:
            menu = sector_menu((a,3,b),(values[l],values[r]),include_sines=True)
            return menu,menu
        left = sector_menu((a,6),(values[l],),include_sines=True)
        right = sector_menu((6,b),(values[r],),include_sines=True)
        return (left,right) if join(left,right) else ((),())

    @cache
    def half(b, center, c):
        left, _ = tips(b[-1], center, c[1], 'central', 'central')
        if left == ():
            return False
        return any(through(b, tips(a, panel, b[1], 'eave','mixed')[1], left)
                   for a in CAT.neighbors(3) for panel in panels)

    words = (T,) if triangle_corners else CAT.corner_words(m)
    return {(b,p,c) for b,c in product(words, repeat=2) for p in panels
            if half(b,p,c) and half(reversed_corner(c),p,reversed_corner(b))}


def certify(m):
    low, high = quad_domain(12,T)
    assert FACE == (6,6,12,4,4,12)
    assert REAL.lt(REAL(rational(COVER[0])),low) and REAL.gt(REAL(rational(COVER[1])),high)
    windows = WINDOWS if m==3 else ()
    # Cut at the window endpoints, so no bisection straddles a boundary.
    cuts = sorted({*COVER, *(p for interval in windows for p in interval)})
    pending = [(a,b,0) for a,b in zip(cuts,cuts[1:])]
    leaves = Counter()
    length = Fraction(0)
    with ctx.workprec(160):
        while pending:
            a,b,depth = pending.pop()
            survivors = roof_candidates(root_ball((a,b)),m)
            within = any(lo<=a and b<=hi for lo,hi in windows)
            if not survivors or (within and all(l==r==T for l,_,r in survivors)):
                leaves[depth] += 1
                length += b-a
                continue
            if depth>=32:
                raise ArithmeticError(f"Unresolved roof {m} on [{a},{b}]")
            mid = (a+b)/2
            pending.extend(((a,mid,depth+1),(mid,b,depth+1)))
    assert length==COVER[1]-COVER[0]
    return dict(sorted(leaves.items()))


def certify_strict_333():
    from parquet_k_roof_endpoint import CUTOFF,endpoint_certificate
    endpoint_certificate()
    # certify(3) establishes triangular crown corners on all coarse windows.
    # The first window below CUTOFF is either geometrically inadmissible or
    # excluded by the one-sided certificate.
    leaves=Counter()
    for lo,hi in WINDOWS:
        lo=max(lo,CUTOFF)
        cuts=sorted({lo,hi,*(v for ab in STRICT_WINDOWS for v in ab if lo<v<hi)})
        pending=[(a,b,0) for a,b in zip(cuts,cuts[1:])]
        while pending:
            a,b,k=pending.pop()
            if any(l<=a and b<=r for l,r in STRICT_WINDOWS):
                continue
            if not roof_candidates(root_ball((a,b)),3,triangle_corners=True):
                leaves[k]+=1
                continue
            if k>=50:
                raise ArithmeticError(f"Unresolved triangle crown on [{a},{b}]")
            mid=(a+b)/2
            pending.extend(((a,mid,k+1),(mid,b,k+1)))
    return dict(sorted(leaves.items()))

if __name__ == '__main__':
    for m in (4,5,3):
        print(m,certify(m),flush=True)
    with ctx.workprec(160):
        print('strict',certify_strict_333(),flush=True)
