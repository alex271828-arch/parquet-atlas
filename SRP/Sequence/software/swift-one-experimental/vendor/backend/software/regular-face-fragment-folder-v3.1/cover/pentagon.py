"""Find a regular pentagon whose two end edges have known unit-distance supports."""


def supports(faces, edges, placed, vertex, centers):
    """Find [a,b,c,d,e], u,v with the four required unit bars before lifting b."""
    neighbors = lambda x: {j if i == x else i for i,j in edges if x in (i,j)}
    if not set(centers) <= placed or len(centers) != 3 or not set(centers) <= neighbors(vertex):
        return []
    rows = []
    for f in faces:
        if len(f) != 5 or vertex not in f:
            continue
        pos = f.index(vertex)
        for direction in (1,-1):
            cycle = [f[(pos + direction*i) % 5] for i in (-1,0,1,2,3)]
            a,b,c,_,e = cycle
            if a not in centers:
                continue
            # u is an extra unit neighbor of b, whose two sign choices are unknown.
            left = ((neighbors(b) & neighbors(c) & placed) - set(centers)) - set(f)
            right = (neighbors(e) & neighbors(a) & placed) - set(f)
            for u in sorted(left):
                for v in sorted(right):
                    rows.append(dict(pentagon=cycle, extra_neighbor=u, end_neighbor=v))
    return rows


def sign_call(row, center):
    a = row['pentagon'][0]
    u, v = row['extra_neighbor'], row['end_neighbor']
    uv = 'S(C(0))' if u == v else f'get({u},{v})'
    return (f'pentagon_signs(q,p[{a}],p[{u}],p[{v}],p[{center}],'
            f'get({center},{u}),get({a},{u}),{uv})')
