"""Find and check an archive cover by varying rectangles and local corner owners.

The eight host codes are supplied by a separate finite set-cover search. For
each map we generate trial site covers, choose an owner separately for each
shared vertex, and require an injective subgraph embedding in one of the hosts.
The certificate records the selected faces, the shared-corner owners, and the
embeddings of the resulting labeled graphs.
"""
import argparse
import ctypes
from functools import lru_cache
import gzip
from gzip import GzipFile
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
from random import Random
import runpy
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from parquet_seed_owner_covers import ARCHIVE, DIRECTORY

HOSTS = ['K}iWBDRIol@r', 'K?hPOngtKuk{', 'K?W_h^Odiv\\e', 'K?C\\DLaUK^mm',
         'KAK?ykmpTH~B', 'KODG_|FZDs{V', 'K`F@oHDMOV{~', 'KQ?GO\\RL\\[}V']
DESTINATION = DIRECTORY / 'site-cover-pentagons.json.gz'


def polygons(ring):
    return {tuple(sorted((vertex, ring[j - 1]))) for j, vertex in enumerate(ring)}


class Sites:
    def __init__(self, faces, selected):
        self.selected = selected
        selected_ids = set(selected)
        perimeter = set()
        edges = set()
        vertices = sorted({v for ring, _ in faces for v in ring})
        self.members = {v: [] for v in vertices}
        for j, i in enumerate(selected):
            for v in faces[i][0]:
                self.members[v].append(j)
        for i, (ring, _) in enumerate(faces):
            sides = polygons(ring)
            edges.update(sides)
            if i in selected_ids:
                perimeter.update(sides)
        site_count = len(selected)
        for v in vertices:
            if not self.members[v]:
                self.members[v].append(site_count)
                site_count += 1
        self.n = site_count
        self.surviving = sorted(edges - perimeter)
        self.shared = [v for v in vertices if len(self.members[v]) > 1]
        self.raw_edges = edges

    def prepare(self):
        self.width = (self.n * (self.n - 1) // 2 + 5) // 6
        self.bits = [[0] * self.n for _ in range(self.n)]
        for b in range(self.n):
            for a in range(b):
                offset = 6 * self.width - 1 - b*(b-1)//2 - a
                self.bits[b][a] = self.bits[a][b] = 1 << offset
        nodes = {}
        pairs = {}
        fixed = 0
        for v in self.shared:
            options = self.members[v]
            local = {owner: sum(self.bits[owner][u] for u in options) for owner in options}
            nodes[v] = local
            fixed |= intersection(local.values())
        for a, b in self.surviving:
            local = {(i, j): self.bits[i][j] for i in self.members[a] for j in self.members[b]}
            pairs[a, b] = local
            fixed |= intersection(local.values())
        self.fixed = fixed
        self.nodes = [(v, vals) for v, vals in nodes.items() if any(m & ~fixed for m in vals.values())]
        self.pairs = [(a, b, vals) for (a, b), vals in pairs.items() if any(m & ~fixed for m in vals.values())]
        relevant = {v for v, _ in self.nodes} | {v for a,b,_ in self.pairs for v in (a,b)}
        self.variable = [v for v in self.shared if v in relevant]

    def labeled_graph(self, owners):
        mask = self.fixed
        for v, choices in self.nodes:
            mask |= choices[owners[v]]
        for a, b, choices in self.pairs:
            mask |= choices[owners[a], owners[b]]
        return chr(63 + self.n) + ''.join(chr(63 + ((mask >> (6*j)) & 63)) for j in reversed(range(self.width)))

    def search(self, fits, attempts):
        self.prepare()
        owners = {v: choices[0] for v, choices in self.members.items()}
        free = [self.members[v] for v in self.variable]
        if prod(map(len, free)) <= attempts:
            stream = product(*free)
        else:
            rng = Random(42419)
            stream = (tuple(rng.choice(m) for m in free) if k > 1 else tuple(m[-k] if k else m[0] for m in free)
                      for k in range(attempts))
        for assignment in stream:
            owners.update(zip(self.variable, assignment))
            g = self.labeled_graph(owners)
            if fits(g) >= 0:
                return [self.selected, [owners[v] for v in self.shared], g]


def intersection(items):
    it = iter(items)
    result = next(it)
    for x in it:
        result &= x
    return result


def matcher(folder, archive):
    src = folder / 'matches.cpp'
    src.write_bytes(archive.read('ports/cover_tri.cpp') + b"""
extern "C" int choose_host(const char* goal, int count, const char** pool) {
    Graph g(goal);
    for(int i=0; i<count; i++) if(matches(g, Graph(pool[i]))) return i;
    return -1;
}
""")
    library = folder / 'matches.so'
    subprocess.run(['c++', '-std=c++17', '-shared', '-fPIC', '-O3', str(src), '-o', str(library)], check=True)
    lib = ctypes.CDLL(str(library))
    lib.choose_host.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.POINTER(ctypes.c_char_p)]
    names = (ctypes.c_char_p * len(HOSTS))(*(g.encode('ascii') for g in HOSTS))
    @lru_cache(None)
    def fits(g):
        return lib.choose_host(g.encode('ascii'), len(HOSTS), names)
    return fits


def selections(faces, first):
    p = [i for i, (_, w) in enumerate(faces) if w == [5]*5]
    rects = [i for i, (_, w) in enumerate(faces) if w == [4]*4]
    yield first
    for k in range(min(len(rects), 12-len(p)) + 1):
        for sub in combinations(rects, k):
            candidate = p + list(sub)
            if set(candidate) != set(first):
                yield candidate


def check(faces, record, host, injection, reference):
    selected, chosen, bare = record
    required = {i for i, (_, w) in enumerate(faces) if w == [5]*5}
    assert len(set(selected)) == len(selected) and required <= set(selected)
    assert all(faces[i][1] in ([4]*4, [5]*5) for i in selected)
    sites = Sites(faces, selected)
    assert sites.n <= 12 and len(sites.shared) == len(chosen)
    owner = {v: members[0] for v, members in sites.members.items()}
    owner.update(zip(sites.shared, chosen))
    links = set()
    for v, members in sites.members.items():
        assert owner[v] in members
        links.update(tuple(sorted((owner[v], other))) for other in members if other != owner[v])
    links.update(tuple(sorted((owner[a], owner[b]))) for a,b in sites.surviving)
    assert all(a != b for a,b in links)
    assert reference['graph6'](sites.n, links) == bare
    assert set(range(sites.n)) == set(owner.values()) | set(range(len(selected)))
    slot_id = {(site, v): (site, j) for site, face in enumerate(selected)
               for j, v in enumerate(faces[face][0])}
    owned = {v: slot_id.get((site, v), (site, 0)) for v, site in owner.items()}
    assert len(set(owned.values())) == len(owned)
    restored = set()
    for i in selected:
        restored |= polygons([owned[v] for v in faces[i][0]])
    restored.update(tuple(sorted((owned[u], owned[v]))) for u, v in sites.surviving)
    assert restored == {tuple(sorted((owned[u], owned[v]))) for u, v in sites.raw_edges}
    h = reference['graph'](host)
    assert len(injection) == sites.n == len(set(injection))
    assert all(0 <= i < 12 for i in injection) and all(injection[a] in h[injection[b]] for a,b in links)


def run(ids, attempts, replay):
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ['check_cores','check_cover']:
            (work / (name+'.py')).write_bytes(archive.read('ports/'+name+'.py'))
        reference = runpy.run_path(str(work/'check_cores.py')) | runpy.run_path(str(work/'check_cover.py'))
        valid_hosts = set(archive.read('ports/triangulations-can.g6').decode().splitlines())
        assert len(HOSTS) == len(set(HOSTS)) == 8 and set(HOSTS) <= valid_hosts
        if replay:
            with gzip.open(DESTINATION, 'rt') as stream:
                saved = json.load(stream)
            assert saved['host_graph6'] == HOSTS
        else:
            fits = matcher(work, archive)
        solutions = {}
        embeddings = {}
        missing = []
        with GzipFile(fileobj=archive.open('ports/pentagons.jsonl.gz')) as ms:
            for line in ms:
                row = json.loads(line)
                key, faces = row['id'], row['faces']
                if ids and key not in ids:
                    continue
                if replay:
                    answer = saved['map_encodings'][key]
                    g = answer[-1]
                    h, injection = saved['labeled_core_embeddings'][g]
                    assert h in HOSTS
                    check(faces, answer, h, injection, reference)
                    solutions[key] = answer
                    embeddings[g] = [h, injection]
                    continue
                first, _ = reference['pick'](faces)
                for choice in selections(faces, first):
                    sites = Sites(faces, choice)
                    if sites.n <= 12 and (answer := sites.search(fits, attempts)):
                        break
                else:
                    missing.append(key)
                    continue
                g = answer[-1]
                if g not in embeddings:
                    h = HOSTS[fits(g)]
                    mp = reference['find_embedding'](reference['graph'](g), reference['graph'](h))
                    assert mp is not None
                    embeddings[g] = [h, mp]
                check(faces, answer, *embeddings[g], reference)
                solutions[key] = answer
        print('Verified maps',len(solutions),'missing',len(missing),missing[:30],flush=True)
        if not ids and not missing:
            assert len(solutions) == 6021
            assert {h for h, _ in embeddings.values()} == set(HOSTS)
            if replay:
                assert solutions == saved['map_encodings'] and embeddings == saved['labeled_core_embeddings']
            else:
                cert = dict(host_graph6=HOSTS, map_encodings=solutions, labeled_core_embeddings=embeddings)
                DESTINATION.write_bytes(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ids', type=Path)
    ap.add_argument('--attempts', type=int, default=128)
    ap.add_argument('--verify-only', action='store_true', help='verify the saved certificate without compiling or searching')
    args = ap.parse_args()
    run(set(json.loads(args.ids.read_text())) if args.ids else None, args.attempts, args.verify_only)
