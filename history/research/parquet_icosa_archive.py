"""Decide fixed-host membership for every five-face archive entry, with independent replay.

Run with the project's python3.10, using --verify to independently check a saved report.
PlacementFinder(host) is also a context manager for unrestricted universal host decoding.
"""
import argparse
from collections import Counter
import ctypes
from functools import cache
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import networkx as nx

from parquet_decode_host import ICOSAHEDRON, check_decoration
from parquet_seed_site_covers import Sites

DIRECTORY = Path(__file__).resolve().parent
ROOT = DIRECTORY.parent
ARCHIVE = ROOT / 'output/pdf/parquet-five-face-seeds/seed-checks.zip'
DEFAULT_OUTPUT = ROOT / 'output/parquet-host-decoder/icosahedron-archive-membership.json.gz'
DEGREES = {3:60, 4:90, 5:108, 6:120}
INT = ctypes.c_int
INTPTR = ctypes.POINTER(INT)
COUNTS = ctypes.c_ulonglong * 2


def ints(values):
    data = tuple(values)
    return (INT * len(data))(*data)


class PlacementFinder:
    """An exact map-to-host membership test. Accepts all unused sites and host edges."""

    def __init__(self, host):
        if not 1 <= len(host) <= 12 or set(host) != set(range(len(host))):
            raise ValueError("expected host vertex set 0..n-1 with 1 <= n <= 12")
        self.host = host

    def __enter__(self):
        self.temp = TemporaryDirectory()
        path = Path(self.temp.name) / 'placement.so'
        subprocess.run(['c++', '-std=c++17', '-O3', '-shared', '-fPIC',
                        str(DIRECTORY/'parquet_icosa_archive.cpp'), '-o', str(path)], check=True)
        self.lib = ctypes.CDLL(str(path))
        self.lib.placement_host.argtypes = [INT, INTPTR, INT, INTPTR]
        self.lib.placement_host.restype = ctypes.c_void_p
        self.lib.release_host.argtypes = [ctypes.c_void_p]
        self.lib.release_host.restype = None
        self.lib.placement_find.argtypes = [ctypes.c_void_p, INT, INTPTR, INTPTR,
                                            ctypes.POINTER(ctypes.c_ulonglong)]
        self.lib.placement_find.restype = ctypes.c_bool
        # Each search node only quotients by automorphisms fixing its assigned host points.
        autos = list(nx.algorithms.isomorphism.GraphMatcher(self.host,self.host).isomorphisms_iter())
        vertices = range(len(self.host))
        neighbors = ints(sum(1 << j for j in self.host[i]) for i in vertices)
        permutations = ints(p[i] for p in autos for i in vertices)
        self.context = self.lib.placement_host(len(self.host), neighbors, len(autos), permutations)
        return self

    def __exit__(self, *args):
        self.lib.release_host(self.context)
        self.temp.cleanup()

    def find(self, facets):
        """Rings use consecutive vertex numbers. Angles are expressed in degrees."""
        n = 1 + max(max(ring) for ring, word in facets)
        if n > 5 * len(self.host):
            return None, (0, 0)
        entries = []
        for ring, word in facets:
            if not all(0 <= i < n for i in ring):
                raise ValueError("invalid vertex number")
            kind = 5 if len(ring)==5 else 4 if len(ring)==4 and all(a==90 for a in word) else 0
            entries.extend((kind, len(ring), *ring))
        witness = (INT * (2+2*len(self.host)+n))()
        counters = COUNTS()
        if not self.lib.placement_find(self.context,len(facets),ints(entries),witness,counters):
            return None, tuple(counters)
        fields = iter(witness)
        chosen = [next(fields) for _ in range(next(fields))]
        injection = [next(fields) for _ in range(next(fields))]
        owners = [next(fields) for _ in range(n)]
        return [chosen, injection, owners], tuple(counters)

    def decoration(self, facets):
        """Compatible with general-mode graph_decorations and check_decoration."""
        record, _ = self.find(facets)
        return None if record is None else decoration(self.host, facets, record)


def decoration(host, facets, record):
    chosen, injection, owners = record
    if len(set(chosen)) != len(chosen) or len(set(injection)) != len(injection):
        raise ValueError("repeated selected face or host site")
    n = 1 + max(max(ring) for ring, _ in facets)
    blocks = [[] for _ in range(n)]
    kinds = ['-'] * len(host)
    for s, face in enumerate(chosen):
        ring, _ = facets[face]
        target = injection[s]
        kinds[target] = 'P' if len(ring)==5 else 'R'
        for j, v in enumerate(ring):
            blocks[v].append((target, j))
    singletons = [v for v,b in enumerate(blocks) if not b]
    if len(chosen)+len(singletons) != len(injection):
        raise ValueError("wrong site count")
    for v, target in zip(singletons, injection[len(chosen):]):
        blocks[v].append((target, 0))
        kinds[target] = 'V'
    return dict(site_types=''.join(kinds), blocks=blocks, owners=owners, facets=facets)


def source_maps(archive):
    for name in ['pentagons','pfree']:
        with gzip.GzipFile(fileobj=archive.open(f'ports/{name}.jsonl.gz')) as stream:
            for row in map(json.loads,stream):
                # Certain archive records retain nonconsecutive external vertex numbers.
                numbered = {v:i for i,v in enumerate(sorted({v for ring,_ in row['faces'] for v in ring}))}
                facets = [([numbered[v] for v in ring],[DEGREES[a] for a in w]) for ring,w in row['faces']]
                yield name, row['id'], facets


def only_host_matcher(folder, archive, code):
    """Archived graph6 subgraph checker, independent of the placement CSP."""
    source = folder/'check.cpp'
    source.write_bytes(archive.read('ports/cover_tri.cpp')+b'''
extern "C" bool check(const char* core,const char* host){
  return matches(Graph(core),Graph(host));
}
''')
    library = folder/'check.so'
    subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3',str(source),'-o',str(library)],check=True)
    lib = ctypes.CDLL(str(library))
    lib.check.argtypes = [ctypes.c_char_p,ctypes.c_char_p]
    lib.check.restype = ctypes.c_bool

    @cache
    def embeds(n,mask):
        width = (n*(n-1)//2+5)//6
        packed = bytes([63+n]+[63+((mask>>(6*j))&63) for j in reversed(range(width))])
        return lib.check(packed,code.encode('ascii'))

    return embeds


def fixed_cover_possible(sites, embeds):
    """Split shared-corner owners first. Each search node tests its mandatory links."""
    sites.prepare()
    choices = {v: sites.members[v] for v in sites.members}
    def feasible():
        fixed = sites.fixed
        terms = []
        for v, vals in sites.nodes:
            terms.append(((v,),[vals[a] for a in choices[v]]))
        for a,b,vals in sites.pairs:
            terms.append(((a,b),[vals[i,j] for i,j in product(choices[a],choices[b])]))
        for _, masks in terms:
            part=masks[0]
            for m in masks[1:]:
                part &= m
            fixed |= part
        if not embeds(sites.n,fixed):
            return False
        scores = Counter()
        for endpoints,masks in terms:
            if any(m & ~fixed for m in masks):
                for v in endpoints:
                    if len(choices[v]) > 1:
                        scores[v] += 1
        if not scores:
            return True
        v = max(scores,key=scores.get)
        old = choices[v]
        for i in old:
            choices[v] = [i]
            if feasible():
                choices[v] = old
                return True
        choices[v] = old
        return False
    return feasible()


def check_negative(facets,host,embeds):
    # Every subset fitting the site budget is iterated directly. All singleton
    # sites follow automatically from the selected face indices.
    p = tuple(i for i,(ring,_) in enumerate(facets) if len(ring)==5)
    r = tuple(i for i,(_,w) in enumerate(facets) if w==[90]*4)
    for k in range(min(len(r),len(host)-len(p))+1):
        for chosen in combinations(r,k):
            sites=Sites(facets,p+chosen)
            if sites.n<=len(host) and fixed_cover_possible(sites,embeds):
                return False
    return True


def run(output,verify):
    graph=nx.from_graph6_bytes(ICOSAHEDRON.encode('ascii'))
    rows={}
    counts=Counter()
    totals=Counter()
    if verify:
        with gzip.open(output,'rt') as f:
            stored=json.load(f)
        assert stored['host_graph6']==ICOSAHEDRON
    with ZipFile(ARCHIVE) as z, TemporaryDirectory() as tmp:
        if verify:
            embeddings=only_host_matcher(Path(tmp),z,ICOSAHEDRON)
        with PlacementFinder(graph) as finder:
            for group,key,facets in source_maps(z):
                if key in rows:
                    raise ValueError("duplicate archive ID")
                witness,work=finder.find(facets)
                totals['eligible_covers_visited']+=work[0]
                totals['partial_placements_visited']+=work[1]
                if verify:
                    known=stored['map_witnesses'][key]
                    if (known is None)!=(witness is None):
                        raise ValueError(f"membership disagrees on {key}")
                    if known is None:
                        assert check_negative(facets,graph,embeddings),key
                    else:
                        check_decoration(graph,decoration(graph,facets,known))
                rows[key]=witness
                counts[group, witness is not None]+=1
    summary={g:{'fits': counts[g,True], 'excluded': counts[g,False]} for g in ['pentagons','pfree']}
    assert len(rows)==6325
    if verify:
        assert set(rows)==set(stored['map_witnesses']) and summary==stored['groups']
    else:
        payload=dict(host_graph6=ICOSAHEDRON,source='seed-checks.zip/ports/{pentagons,pfree}.jsonl.gz',
                     scope='All entries in the two specified archive files.',
                     witness_format='Selected face indices, injective site images, owners by increasing original vertex ID. A null entry excludes every permissible cover and ownership.',
                     groups=summary,search=dict(totals),map_witnesses=rows)
        output.write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
    print(summary,dict(totals),flush=True)


def export_types(membership, destination):
    """Write the witnessed positive facet maps and their complete host encodings."""
    from parquet_decode_host import fingerprint, polygon_kind, project_code
    from tempfile import NamedTemporaryFile
    with gzip.open(membership,"rt") as stream:
        data = json.load(stream)
    host = nx.from_graph6_bytes(data["host_graph6"].encode())
    rows = []
    with ZipFile(ARCHIVE) as z:
        for group, uid, facets in source_maps(z):
            placement = data["map_witnesses"][uid]
            if placement is None:
                continue
            if fingerprint(project_code(facets)) != uid:
                raise ValueError("archive fingerprint differs")
            item = decoration(host, facets, placement)
            check_decoration(host, item)
            rows.append(dict(id=uid, vertices=len(item["blocks"]),
                             face_counts=dict(Counter(polygon_kind(w) for _,w in facets)),
                             **item))
    if len(rows) != sum(g["fits"] for g in data["groups"].values()):
        raise ValueError("export inventory mismatch")
    rows.sort(key=lambda item: (item["vertices"], item["id"]))
    with NamedTemporaryFile(dir=destination.parent, delete=False) as raw:
        temp = Path(raw.name)
        with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as stream:
            for row in rows:
                stream.write(json.dumps(row,separators=(",",":")).encode()+b"\n")
    temp.replace(destination)
    print(f"Exported {len(rows)} verified host encodings",flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-o','--output',type=Path,default=DEFAULT_OUTPUT)
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--export-types',type=Path,
                        help="also export all positive angular maps and their witnesses as compressed JSONL")
    args=parser.parse_args()
    run(args.output,args.verify)
    if args.export_types:
        export_types(args.output,args.export_types)
