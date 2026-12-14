"""Parquet Atlas: the eight early passes admitting attachments to prism walls.

Replay the original cyclotomic witnesses, checking every unmarked labelled map
against the register.  Each site is a bottom edge i -> i+1 (indices modulo n).
Vertical means parallel to the prism axis. The optional P/K band extends
the final wall and is recorded separately from the end it carries.

Run python3.10 research/parquet_prisms_walls.py for the geometric audit.
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from math import cos, dist, isclose, pi, sin
from pathlib import Path

from flint import ctx
import parquet_f_cap_witnesses as f
import parquet_hp_witnesses as hp
import parquet_one_tilt_closures as tilt
import parquet_octagon_rim_rectangles as octagon
import parquet_pentagon_witnesses as p
import parquet_k_witnesses as k
import parquet_acute_heptagon_geometry as w
from parquet_eleven_333_witnesses import verify_tiling, walk

OUT = Path(__file__).resolve().parents[1] / 'output'
SITES = {'F': [2, 6], 'O': [3], 'H': [3], 'Hp': [0, 3], 'mixed octagon': [0, 4],
         'P': [2], 'K': [0, 3], 'W': [3]}
END_NAMES = {
    'none': 'flat', 'right prism': 'flat', 'flat': 'flat',
    'rectangle': 'frustum', 'rectangular_end': 'frustum',
    'rectangular frustum': 'frustum', 'frustum': 'frustum',
    'apex': 'point', 'point': 'point', 'square_pyramid': 'point',
    'width closes': 'vertical ridge', 'height closes': 'horizontal ridge',
    'vertical_ridge': 'vertical ridge', 'horizontal_ridge': 'horizontal ridge',
    'vertical ridge': 'vertical ridge', 'horizontal ridge': 'horizontal ridge',
}


def read(name):
    return json.loads((OUT / f'parquet-{name}.json').read_text())


def _models():
    """Each row carries its original hash and a constructor for either embedding."""
    for row in read('f-cap-witnesses')['witnesses']:
        ends = row['cap_kinds']
        yield 'F', row, 'plain', ends, lambda trig, ends=ends: f.model(ends, trig)

    for name, seed in [('O', tilt.O), ('H', tilt.H)]:
        # The one-tilt file only records the four nontrivial caps.
        for row in [{}] + [r for r in read('one-tilt-closures')['types'] if r['seed'] == name]:
            h = row.get('prism_height', 2)
            caps = {tilt.TILT: (tilt.WIDTH, row['terminal_side_decrease'])} if row else {}
            def model(trig, seed=seed, h=h, caps=caps):
                return f.capped_prism(tilt.base_vertices(seed, trig), seed, h, caps, trig)
            yield name, row, 'plain', [row.get('cap', 'none')], model

    for row in read('hp-witnesses')['witnesses']:
        ends = row['cap_kinds']
        def model(trig, ends=ends):
            return hp.model(ends, trig, exact=not hasattr(trig[0][0], 'contains'))
        yield 'Hp', row, 'plain', ends, model

    for row in read('octagon-closures')['types']:
        if row['family'].startswith('slab'):
            continue
        ends = row.get('cap_types', []) + ['none'] * (2-len(row.get('cap_types', [])))
        widths = [f.CAPS[end][0] for end in ends]
        caps = {4*j: f.CAPS[end] for j, end in enumerate(ends) if end != 'none'}
        def model(trig, widths=widths, caps=caps):
            return octagon.model(widths, caps, trig)
        yield 'mixed octagon', row, 'plain', ends, model

    for row in read('pentagon-belts')['verified_closed_examples']:
        profile, end = row['profile'], row['terminal_taper']
        def model(trig, profile=profile, end=end):
            return p.model(trig, profile, end)
        yield 'P', row, 'plain' if profile == 'prism' else profile, [end or 'none'], model

    for row in read('k-closed-witnesses'):
        params = row['dimensions_s_w_h_H_and_decreases']
        profile = 'plain' if row['K_faces'] == 2 else 'trapezoid'
        def model(trig, params=params):
            return k.model(trig, *params)
        yield 'K', row, profile, [row['crown'], row['floor']], model

    for row in read('acute-heptagon-closures')['types']:
        decrease = row['cap_dimension_decrease']
        caps = {w.CROWN: (row['crown_width'], decrease)} if decrease else {}
        def model(trig, caps=caps, h=row['prism_height']):
            return f.capped_prism(w.heptagon(trig), w.SEED, h, caps, trig)
        yield 'W', row, 'plain', [row['name']], model


def _groups(n, sites, ends, profile, count):
    """Return face indices for each end and for the four added band panels."""
    size = {'flat': 1, 'frustum': 5, 'point': 4, 'vertical ridge': 4,
            'horizontal ridge': 4, 'none': 0}
    groups, band = [], []
    cursor = 2
    for i in range(n):
        if profile != 'plain' and abs(i-sites[-1]) <= 1:
            continue  # last wall and the two extended faces are appended below
        if i not in sites:
            cursor += 1
            continue
        stop = cursor + size[ends[sites.index(i)]]
        groups.append(list(range(cursor, stop)))
        cursor = stop
    if profile != 'plain':
        band = list(range(cursor, cursor+4))
        cursor += 4
        groups.append(list(range(cursor, cursor+size[ends[-1]])))
        cursor += size[ends[-1]]
    assert cursor == count and len(groups) == len(sites)
    return groups, band


def _trapezoid(a, b, c, d):
    """AB is the long base, and the angles at A and B are 60 degrees."""
    leg, long = dist(a,d), dist(a,b)
    def split(u, v, t):
        return [x+t*(y-x) for x,y in zip(u,v)]
    if isclose(long, 2*leg):
        mid = split(a, b, .5)
        return [[a, mid, d], [mid, b, c], [mid, c, d]]
    e, h = split(a, d, .5), split(b, c, .5)
    u, v = split(a, b, leg/(2*long)), split(b, a, leg/(2*long))
    return [[a, u, e], [v, b, h], [u, v, h, c, d, e]]


def _w_tiles(z):
    # The heptagon is twice the original square-triangle tiling, with
    # clockwise directions, so use the conjugate cyclotomic embedding.
    tiles = []
    for anchor, direction, sides in verify_tiling(w.BASE_LENGTHS, w.TILING):
        tile, q = [], anchor
        for j in range(sides):
            tile.append([2*sum(a*cos(t*pi/6) for t,a in enumerate(q)),
                         -2*sum(a*sin(t*pi/6) for t,a in enumerate(q)), z])
            q = walk(q, (direction + j*(12//sides)) % 12)
        tiles.append(tile)
    return tiles


def _tiles(name, vertices, facets, oriented):
    """Use each witness's pentagonal or rectangular core and its added strips."""
    out = {}
    for i, (ring, labels) in enumerate(facets):
        if len(set(labels)) == 1:
            continue
        points = [vertices[j] for j in ring]
        def poly(*ids):
            return [points[j] for j in ids]
        def z(*ids):
            return _trapezoid(*poly(*ids))
        if i >= 2:
            if labels == (3,3,6,6):
                parts = z(0,1,2,3)
            elif labels == (4,12,3,12,4):
                parts = [poly(0,1,3,4), poly(1,2,3)]
            else:
                assert labels == (4,12,6,6,12,4)
                parts = [poly(0,1,4,5), *z(4,1,2,3)]
        elif name == 'F':
            parts = [poly(0,1,4,5,8), *z(4,1,2,3), *z(8,5,6,7)]
        elif name == 'O':
            parts = [poly(1,2,5,6,7), poly(7,0,1), *z(5,2,3,4)]
        elif name == 'H':
            parts = [poly(1,2,3,4,5), poly(5,0,1)]
        elif name == 'Hp':
            parts = [poly(2,3,4,5,6), *z(2,6,0,1)]
        elif name == 'mixed octagon':
            parts = [poly(2,3,6,7), *z(2,7,0,1), *z(6,3,4,5)]
        elif name == 'P':
            parts = [poly(1,2,3,4), poly(4,0,1)]
        elif name == 'K':
            parts = [poly(2,3,4,5), *z(2,5,0,1)]
        else:
            assert name == 'W'
            parts = _w_tiles(points[0][2])
        out[i] = parts if ring == oriented[i][0] else [part[::-1] for part in parts]
    return out


@lru_cache(None)
def _all():
    result = []
    with ctx.workprec(192):
        exact, balls = f.trig_tables()
        for name, row, profile, kinds, model in _models():
            obj, approx = model(exact), model(balls)
            f.verify_geometry(obj, approx, exact)
            coords, facets = approx
            vertices = [list(map(float, pt)) for pt in coords]
            oriented = f.oriented_faces(facets)
            code = f.canonical_map(oriented)
            key = sha256(repr(code).encode()).hexdigest()
            if row:
                assert key == row.get('unmarked_map_sha256', row.get('unmarked_canonical_map_sha256'))
            n = len(facets[0][0])
            assert facets[0][0] == list(range(n)) and facets[1][0] == list(range(n, 2*n))
            ends = [END_NAMES[kind] for kind in kinds] if profile != 'triangle' else ['none']
            sites = SITES[name]
            groups, band = _groups(n, sites, ends, profile, len(facets))
            result.append({
                'pass': name, 'hash': key, 'vertices': vertices,
                'faces': [list(v) for v,_ in oriented], 'angles': [list(a) for _,a in oriented],
                'bases': [0,1], 'sites': sites, 'ends': ends, 'profile': profile,
                'groups': groups, 'band': band, 'height': vertices[n][2],
                'tiles': _tiles(name, vertices, facets, oriented),
            })
    assert len(result) == len(set(r['hash'] for r in result)) == 114
    assert Counter(r['pass'] for r in result) == {
        'F': 15, 'O': 5, 'H': 5, 'Hp': 25, 'mixed octagon': 15, 'P': 11, 'K': 33, 'W': 5}
    return result


def _bare(row):
    return not row['band'] and set(row['ends']) == {'flat'}


def walls():
    return [row for row in _all() if not _bare(row)]


def bare_prisms():
    return [row for row in _all() if _bare(row)]


if __name__ == '__main__':
    import numpy as np
    from shapely.geometry import Polygon
    from shapely.ops import unary_union

    for row in _all():
        verts = np.array(row['vertices'])
        for site, group, end in zip(row['sites'], row['groups'], row['ends']):
            if row['band'] and site == row['sites'][-1]:
                # The lower rectangular strip meets the end in its outer edge.
                rim = set(row['faces'][row['band'][2]]) - set(row['faces'][0])
            else:
                rim = {site, (site+1) % len(row['faces'][0])}
            if group:
                assert rim <= set(row['faces'][group[0]])
            assert [len(row['faces'][j]) for j in group] == {
                'flat': [4], 'none': [], 'point': [3]*4, 'frustum': [4]*5,
                'vertical ridge': [3,4,3,4], 'horizontal ridge': [4,3,4,3],
            }[end]
        for i, ring in enumerate(row['faces']):
            a,b,c = verts[ring[:3]]
            u = (b-a)/np.linalg.norm(b-a)
            normal = np.cross(u,c-a)
            normal /= np.linalg.norm(normal)
            assert (a-verts.mean(axis=0)) @ normal > 0
            if i not in row['tiles']:
                assert len(set(row['angles'][i])) == 1
                continue
            plane = np.array([u, np.cross(normal,u)]).T
            whole = Polygon((verts[ring]-a) @ plane)
            polygons = []
            for tile in row['tiles'][i]:
                pts = np.array(tile)
                assert np.max(np.abs((pts-a) @ normal)) < 1e-8
                edges = np.roll(pts,-1,axis=0)-pts
                assert np.cross(edges[0],edges[1]) @ normal > 0
                edges /= np.linalg.norm(edges,axis=1)[:,None]
                assert np.allclose((edges*np.roll(edges,1,axis=0)).sum(axis=1),cos(2*pi/len(pts)))
                # Snap shared vertices before overlay, removing sub-ulp gaps.
                polygons.append(Polygon(np.round((pts-a) @ plane, 11)))
            assert abs(sum(q.area for q in polygons)-whole.area) < 1e-8
            assert whole.symmetric_difference(unary_union(polygons)).area < 1e-8
    assert len(walls()) == 106 and len(bare_prisms()) == 8
    print('Verified 106 wall constructions and their eight bare prisms.')
