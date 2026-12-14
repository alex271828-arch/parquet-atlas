"""Classify a complete host candidate stream using the completed rooted PP searches.

For an additional Z-bearing map, *every* Z must have a surviving rooted
first layer, unless the map is an explicitly saved undecided exception.
The two orientations of each trapezoid are alternative readings of the same
root. Representatives from completed branches enter before this test.

Recreate the input with parquet_host_shell_screen.py HOST N --candidates
STREAM -o SCREEN. Supply the matching screen report alongside the stream.
"""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from parquet_decode_host import (LABEL, check_decoration, fingerprint, geometry_replay,
                                parse_host, project_code, resolve)
from parquet_host_no_z import maximal_maps
from parquet_host_shell_survivors import groups, facets_for, compatible, vertex_stars
from parquet_host_shell_shards import sha256
from parquet_host_saved_exceptions import pending_sources
from parquet_icosa_archive import PlacementFinder, ARCHIVE, source_maps
from parquet_small_z_five_controls import marks
from parquet_small_z_shared_stars import ID
from pp60_exhaust.flowers_archive import CATALOGUES, FINISH

OUTPUT = Path(__file__).resolve().parents[1]/"output"
Z_MASKS = {3,6,9,12}


def read(path):
    with gzip.open(OUTPUT/path, "rt") as stream:
        return json.load(stream)


@lru_cache(maxsize=1)
def dependencies():
    finish = read(FINISH)
    all_rings = read("parquet-small-z-census.json.gz")["belts"]
    allowed = {(tuple(map(tuple, all_rings[name]["ring"])), code)
               for name, codes in finish["frontier"].items() for code, mask in codes.items() if mask}
    registered = set().union(*(set(read(path)[field]) for path, field in CATALOGUES))
    assert len(registered) == finish["catalogue_types"] == 6195
    pending = set(finish["open_map_ids"])
    assert len(pending) == finish["census"]["unverified_saved_maps"] == 16
    return allowed, registered, pending


def supported(coded, allowed):
    readings = iter(marks(coded, only_five=False))
    count = 0
    for forward in readings:
        backward = next(readings)
        if not any((ring, "".join(str(ID[w]) for w in words)) in allowed
                   for ring, words in (forward, backward)):
            return False
        count += 1
    if not count:
        raise ValueError("rooted test needs a trapezoid")
    return True


def degree_test(rings):
    # A root in the remaining library has degrees 4444 or 4455, with both
    # degree-five vertices acute in the latter. Inspect that association via
    # the full fan checker later, keeping this inexpensive bound symmetric.
    degree = Counter(v for ring in rings for v in ring)
    return [(j, sorted(degree[v] for v in r)) for j,r in
            enumerate(f for f in rings if len(f)==4)]


def vertex_profiles(rings):
    """Relabeling-invariant preliminary index for known physical graphs."""
    profiles = {}
    for ring in rings:
        for v in ring:
            profiles.setdefault(v, []).append(len(ring))
    return tuple(sorted(tuple(sorted(row)) for row in profiles.values()))


def unmarked(rings):
    angles = {3:60, 4:90, 5:108}
    return project_code([(r, (angles[len(r)],)*len(r)) for r in rings])


def known_for_order(order, host):
    _, registered, pending = dependencies()
    ids, results = set(), {}
    special, index = {}, {}
    with ZipFile(ARCHIVE) as archive, PlacementFinder(host) as finder:
        for _, uid, facets in source_maps(archive):
            ids.add(uid)
            if len({v for ring,_ in facets for v in ring}) != order:
                continue
            witness = finder.decoration(facets)
            if witness is not None:
                check_decoration(host, witness)
                results[uid] = "known PP"
                rings = [r for r, _ in facets]
                by_graph = index.setdefault(vertex_profiles(rings), {})
                by_graph.setdefault(unmarked(rings), set()).add(uid)
        for uid, _, _, facets in pending_sources():
            if len({v for ring,_ in facets for v in ring}) == order:
                witness = finder.decoration(facets)
                if witness is not None:
                    check_decoration(host, witness)
                    special[uid] = facets
    if not registered <= ids:
        raise ValueError("registered exceptions missing from the decoded archive")
    if ({uid for uid, _ in maximal_maps().values()} - ids or
            {uid for uid, *_ in pending_sources()} != pending):
        raise ValueError("incomplete catalogue inputs")
    return ids, results, special, index


def run(stream, screen, timeout):
    meta = json.loads(screen.read_text())
    if meta.get("modulus",1) != 1:
        raise ValueError("classify a complete order, using the combined report for a sharded run")
    digest = sha256(stream)
    if meta.get("stream_sha256",digest) != digest:
        raise ValueError("candidate stream digest differs from producer receipt")
    order = meta["vertices"]
    host = parse_host(meta["host_graph6"])
    allowed, _, _ = dependencies()
    known, results, exceptions, index = known_for_order(order, host)
    witnessed = set()
    bins = Counter()
    checked, extras = set(), {}

    def decide(uid, facets):
        if uid in extras:
            return
        geometry = resolve(facets,timeout)
        if geometry["status"] == "realized":
            results[uid] = "new PP"
        extras[uid] = dict(facets=facets, geometry=geometry)
        geometry_replay(extras[uid],timeout)

    for uid, facets in exceptions.items():
        decide(uid, facets)
    with stream.open() as file:
        for rings, words in groups(file):
            if len({v for r in rings for v in r})!=order:
                raise ValueError("wrong physical order in candidate stream")
            bad = [j for j,deg in degree_test(rings) if deg not in ([4,4,4,4],[4,4,5,5])]
            stars = vertex_stars(rings)
            graphs = index.get(vertex_profiles(rings))
            sought = graphs.get(unmarked(rings),set()).copy() if graphs else set()
            for word in words:
                if sought:
                    uid = fingerprint(project_code(facets_for(rings,word)))
                    if uid in sought:
                        sought.remove(uid)
                        witnessed.add(uid)
                if not any(w in Z_MASKS for w in word):
                    bins["without_Z"] += 1
                    continue
                if any(word[j] in Z_MASKS for j in bad):
                    bins["root_degree_outside_frontier"] += 1
                    continue
                facets = facets_for(rings,word)
                coded = [(r, tuple(LABEL[a] for a in angles)) for r,angles in facets]
                if not supported(coded,allowed):
                    bins["root_layer_outside_frontier"] += 1
                    continue
                if not compatible(stars,facets):
                    bins["incompatible_propagated_dihedrals"] += 1
                    continue
                bins["all_Z_layers_and_local_folds"] += 1
                uid = fingerprint(project_code(facets))
                if uid in checked:
                    continue
                checked.add(uid)
                if uid in known:
                    assert uid in results
                    continue
                decide(uid, facets)
    expected = meta["counts"]["retained_labelled_markings"]
    if sum(bins.values()) != expected:
        raise ValueError("incomplete screened candidate stream")
    if witnessed != set(key for key in results if key in known):
        raise ValueError("a known positive is missing from the generated angular stream")
    return dict(vertices=order, host_graph6=meta["host_graph6"],
                stream_sha256=digest, generated_known_types=len(witnessed),
                saved_exceptions_fitting_host=sorted(exceptions),
                counts=bins, surviving_types=sorted(checked), unregistered=extras,
                pending=sum(row["geometry"]["status"]=="pending" for row in extras.values()),
                realized=len(results), types=sorted(results))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stream",type=Path)
    p.add_argument("screen",type=Path)
    p.add_argument("-o","--output",type=Path,required=True)
    p.add_argument("--geometry-timeout-ms",type=int)
    args=p.parse_args()
    data=run(args.stream,args.screen,args.geometry_timeout_ms)
    args.output.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    print(json.dumps({k:v for k,v in data.items() if k not in ("types","unregistered","surviving_types")}))
