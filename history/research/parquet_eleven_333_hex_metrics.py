"""Four strict convex realizations above the hexagonal (3,3,3) rim.

Number the hexagon edges 0,...,5 from the original direction pi/6. Edge 5
is the rim edge of the face meeting only the exceptional basal corner.
"""
import json

from flint import ctx

from parquet_eleven_333_witnesses import GROWING_BASE, verify as check_base_dissections
from parquet_f_cap_witnesses import add, canonical_map, left, scale, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig


def model(shrinking_parity, collapsed):
    half = REAL(1)/2
    root_three = REAL(3).sqrt()
    height = (root_three - 1).sqrt()
    directions = []
    d = (REAL(1), REAL(0))
    for _ in range(12):
        directions.append(d)
        d = add(scale(d, root_three/2), scale(left(d), half))

    # In any model the lengths below the hexagon are 1,b_0,1,b_1,...,1,b_5,
    # with b_5=0. Planar closure gives b_0-b_3=b_2=b_4-b_1>0.
    # Consequently the shortest even hex edge is uniquely 2, and the
    # shortest odd edge is uniquely 5. The following integer base already
    # has a certified dissection; it witnesses all four possibilities.
    b = GROWING_BASE
    assert b[0]-b[3] == b[2] == b[4]-b[1] and b[5] == 0
    lengths = [w+1 for w in b]
    shrinking = list(range(shrinking_parity, 6, 2))
    shortest = min(shrinking, key=lambda j: lengths[j])
    assert shortest == (2, 5)[shrinking_parity]
    length = REAL(lengths[shortest]) if collapsed else half
    upper_lengths = [w-length if j in shrinking else REAL(w) for j,w in enumerate(lengths)]

    points = []
    faces = []

    def vertex(p):
        if p not in points:
            points.append(p)
        return points.index(p)

    def unique(ids):
        return list(dict.fromkeys(ids))

    p = (REAL(0), REAL(0))
    q = (half, root_three/2-1)
    basal, rim = [], []
    for j, u in enumerate(directions):
        basal.append(vertex((*p, REAL(0))))
        rim.append(vertex((*q, height)))
        p = add(p, scale(u, b[j//2] if j % 2 else 1))
        q = add(q, scale(u, lengths[j//2] if j % 2 else 0))
    assert p == (REAL(0), REAL(0)) and q == (half, root_three/2-1)
    faces.append((unique(basal), (6,) + (12,)*10))
    for j in range(12):
        k = (j+1) % 12
        cycle = unique([basal[j],basal[k],rim[k],rim[j]])
        faces.append((cycle, (3,)*3 if len(cycle) == 3 else (6,6,3,3)))

    # At a rim vertex the upper spoke projects perpendicular to its
    # adjacent rectangular wall's base, into the hexagon. Its projection
    # has length s/sqrt(3) and its vertical component is s*sqrt(2/3).
    middle = rim[1::2]
    top = []
    for j, idx in enumerate(middle):
        rect = (j-1) % 6 if j in shrinking else j
        xy = add(points[idx][:2], scale(left(directions[2*rect+1]), length/root_three))
        top.append(vertex((*xy, height + length*(REAL(2)/3).sqrt())))
    active = [j for j,w in enumerate(upper_lengths) if w != 0]
    assert len(active) == (5 if collapsed else 6)
    for j in range(6):
        k = (j+1) % 6
        u = directions[2*j+1]
        assert points[top[k]][:2] == add(points[top[j]][:2], scale(u, upper_lengths[j]))
        ring = unique([middle[j],middle[k],top[k],top[j]])
        labels = (4,)*4 if j not in shrinking else ((3,)*3 if len(ring) == 3 else (3,3,6,6))
        faces.append((ring, labels))
    top_word = tuple(6//((j-active[i-1]) % 6) for i,j in enumerate(active))
    faces.append(([top[j] for j in active], top_word))
    # Every top edge direction belongs to the triangular grid. Trimming
    # small equilateral triangles at its 60-degree corners leaves a
    # hexagon with six 120-degree angles. This proves top parquettability.
    return (points, faces), {'shrinking_rim_edges': shrinking,
                             'triangular_rim_edges': [shortest] if collapsed else [],
                             'upper_spoke_length': str(lengths[shortest]) if collapsed else '1/2',
                             'terminal_face_word': top_word}


def certify():
    ctx.prec = 192
    assert any(w['panels'] == 'TTTTTT' for w in check_base_dissections())
    trig_table = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (3,4,6,12)}
    rows, codes = [], set()
    for parity in (0, 1):
        for collapsed in (False, True):
            (vertices, faces), row = model(parity, collapsed)
            balls = [tuple(ball(x) for x in p) for p in vertices]
            verify_geometry((vertices, faces), (balls, faces), trig_table)
            code = canonical_map(faces)
            assert code not in codes
            codes.add(code)
            row['vertices'] = len(vertices)
            row['edges'] = len(code)//2
            row['faces'] = len(faces)
            assert row['vertices'] - row['edges'] + row['faces'] == 2
            rows.append(row)
    return rows


if __name__ == '__main__':
    print(json.dumps(certify(), indent=2))
