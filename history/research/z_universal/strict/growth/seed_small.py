"""Build the no-Z boundary of the five-letter alphabet without pass Z inputs.

All lengths can be one, with A split across its short diagonal. Use the
ordinary Platonic, Archimedean and Johnson list plus prisms, antiprisms
and the corrected conditional-edge list as the external classification.
For each eligible conditional-edge entry the OFF normals only suggest
pairs and folds. Verify the proposed maximal map exactly. Splitting its
A's recovers the prescribed unit tiling, hence the same convex metric.
"""
from collections import Counter, defaultdict
import argparse
import json
from pathlib import Path
import re
from zipfile import ZipFile

import networkx as nx
from bs4 import BeautifulSoup
from certify import HERE, P, Q, check, links
from pentagon_links import suggest, verify
from reduce_maps import key, edges

ROOT = HERE.parents[3]
SOURCE = ROOT / 'research/sde17/patches/source'
OUT = ROOT / 'output/z-universal/strict/terminal-growth/seeds'


def orient(faces):
    dual = defaultdict(list)
    twins = {}
    for j, (vs, w) in enumerate(faces):
        check(len(vs) == len(w) == len(set(vs)))
        for x, y in zip(vs, vs[1:]+vs[:1]):
            e = tuple(sorted((x, y)))
            if e in twins:
                i, direction = twins.pop(e)
                flip = direction == (x < y)
                dual[i].append((j, flip))
                dual[j].append((i, flip))
            else:
                twins[e] = (j, x < y)
    check(not twins)
    q = [0]
    flips = {0: False}
    for i in q:
        for j, flag in dual[i]:
            f = flips[i] ^ flag
            if j not in flips:
                q.append(j)
                flips[j] = f
            check(flips[j] == f)
    check(len(q) == len(faces))
    out = [[v[::-1], w[::-1]] if flips[i] else [v, w] for i, (v, w) in enumerate(faces)]
    ee, fans = links(out)
    check(len(ee) == sum(len(v) for v, w in out)//2 == len(fans)+len(out)-2)
    return out


def regular(rings):
    return orient([(list(v), [len(v)]*len(v)) for v in rings])


def ordinary():
    count = 0
    johnson = set()
    for page in sorted(SOURCE.glob('*.html')):
        for block in page.read_text().split('<DIV name="miniConvex">')[1:]:
            count += 1
            j = re.search(r"\(J(\d+)\)", block)
            if j:
                johnson.add(int(j[1]))
            name = re.search(r'<A href=([^>]+)>(.*?)</A>', block, re.S)[2]
            fields = dict(re.findall(r'class=(\w+) value="([^"]*)"', block))
            rings = [list(map(int, row.replace('#', '').split()))
                     for row in fields['Faces'].split(',')]
            if all(3 <= len(r) <= 5 for r in rings):
                yield name, regular(rings)
    check(count == 107 and johnson == set(range(1, 93)))
    for name in ('tetrahedral', 'cubical', 'octahedral', 'dodecahedral', 'icosahedral'):
        ok, embed = nx.check_planarity(getattr(nx, name+'_graph')())
        check(ok)
        seen = set()
        rings = [embed.traverse_face(x, y, seen) for x, y in embed.edges if (x, y) not in seen]
        yield name, regular(rings)
    for n in range(3, 6):
        bases = [list(range(n)), list(range(n, 2*n))]
        walls, triangles = [], []
        for i in range(n):
            j = (i+1) % n
            walls.append([i, j, n+j, n+i])
            triangles.extend(([i, j, n+i], [n+i, n+j, j]))
        yield f'{n}-prism', regular(bases+walls)
        yield f'{n}-antiprism', regular(bases+triangles)


def conditionals():
    folder = Path(__file__).resolve().parent/'sources/boundary-data'
    table = folder/'parquet-c5-conditional-index.html'
    archive = folder/'parquet-c5-conditional-edges.zip'
    entries = BeautifulSoup(table.read_bytes(), 'html.parser').select('table.sortable tbody tr')
    with ZipFile(archive) as z:
        names = {p for p in z.namelist() if p.endswith('.off')}
        check(len(entries) == len(names) == 78)
        for tr in entries:
            td = tr.select('td')
            n = int(td[5].get_text(strip=True))
            t,r,p,h,o,d,a,other = [int(c.get_text(strip=True) or 0) for c in td[8:16]]
            ident = re.search(r"writeImageViewer\('([^']+)'", str(td[4]))[1]
            path = "polyhedra-data/"+ident+".off"
            names.remove(path)
            if h or o or d or other:
                continue
            check(a > 0)
            lines = (s for line in z.read(path).decode("ascii").splitlines()
                     if (s := line.partition("#")[0].strip()))
            check(next(lines) == 'OFF')
            order, faces, _ = map(int, next(lines).split())
            check(order == n)
            xyz = [next(lines).split()[:3] for _ in range(n)]
            rings = []
            for _ in range(faces):
                fields = next(lines).split()
                size = int(fields[0])
                ring = list(map(int, fields[1:size+1]))
                check(len(set(ring)) == len(ring) == size and all(0<=v<n for v in ring))
                rings.append(ring)
            check(Counter(map(len, rings)) == Counter({3:t+2*a,4:r,5:p}))
            yield ident, xyz, regular(rings), a
        check(not names)


def coarsen(tiles, joins):
    sides = defaultdict(list)
    for i, (v, _) in enumerate(tiles):
        for e in edges(v):
            sides[e].append(i)
    gone, oblique = set(), []
    for x, y in joins:
        i, j = sides[x, y]
        check(i not in gone and j not in gone)
        gone.update((i, j))
        a, = set(tiles[i][0]) - {x, y}
        b, = set(tiles[j][0]) - {x, y}
        oblique.append(([x, a, y, b], [6, 3, 6, 3]))
    # The x-y diagonal in each new rhombus gives exactly the removed triangles.
    return orient([f for i, f in enumerate(tiles) if i not in gone] + oblique)


def estimates(faces, xyz):
    import numpy as np
    pts = np.array(xyz, dtype=float)
    normals = defaultdict(list)
    for v, _ in faces:
        a, b, c = pts[v[:3]]
        t = np.cross(b-a, c-a)
        t /= np.linalg.norm(t)
        for e in edges(v):
            normals[e].append(t)
    return {e: float(np.dot(x, y)) for e, (x, y) in normals.items()}


def certified(name, xyz, tiles, a, saved):
    if saved is None:
        cosines = estimates(tiles, xyz)
        joins = sorted(sorted(cosines, key=cosines.get, reverse=True)[:a])
    else:
        joins = list(map(tuple, saved['diagonals']))
    check(len(joins) == a)
    faces = coarsen(tiles, joins)
    pairs, fans = links(faces)
    if saved is None:
        guesses = estimates(faces, xyz)
        cert = suggest(fans, [guesses[e] for e in pairs])
    else:
        cert = saved['witness']
    check(verify(fans, len(pairs), cert) == [])
    # On a no-Z equality parent used below, all five folds at every
    # apex have cosine sqrt(5)/3. Check this also for conditional maps.
    p = sum(len(v) == 5 for v, w in faces)
    if p <= 9 and p + sum(w == '33333' for w, _ in fans) == 12:
        check(p > 0)
        values = [P(t[:-1])/Q(t[-1]) for t in cert['values']]
        root5 = 1 - 2*values.pop(0)
        h = P(cert['polynomial'])
        for w, rays in fans:
            if w == '33333':
                check(all(not ((4*values[e] - root5) % h) for e in rays))
    return faces, dict(id=name, diagonals=joins, witness=cert)


def jsonl(rows):
    return ''.join(json.dumps(row, separators=(',', ':'))+'\n' for row in rows)


def generate(out, replay):
    out.mkdir(parents=True, exist_ok=True)
    witness = out/'conditional-witnesses.jsonl'
    old = {o['id']: o for o in map(json.loads, witness.read_text().splitlines())} if replay else {}
    maps = {}
    for name, fs in ordinary():
        k = key(fs)
        maps.setdefault(k, dict(faces=fs, source=[]))['source'].append(name)
    # The only eligible ordinary d=0 sources are the icosahedron and
    # the triaugmented dodecahedron, with regular pentagonal apex links.
    ends = {r['source'][0] for r in maps.values()
            if (p := sum(len(v)==5 for v, w in r['faces'])) <= 9 and
            p + sum(word=='33333' for word, _ in links(r['faces'])[1]) == 12}
    check(ends == {'icosahedral', 'Triaugmented Dodecahedron'})
    print('ordinary', len(maps), flush=True)
    certs = []
    for name, xyz, tiles, a in conditionals():
        try:
            fs, w = certified(name, xyz, tiles, a, old[name] if replay else None)
        except Exception as error:
            raise ArithmeticError(f'Uncertified conditional entry {name}') from error
        certs.append(w)
        k = key(fs)
        check(k not in maps)
        maps[k] = dict(faces=fs, source=[name])
    print('conditional', len(certs), flush=True)
    data = list(maps.values())
    for path, text in [(witness, jsonl(certs)), (out/'no-z.jsonl', jsonl(data))]:
        if replay:
            check(path.read_text() == text)
        else:
            path.write_text(text)
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    generate(args.output, args.verify)
