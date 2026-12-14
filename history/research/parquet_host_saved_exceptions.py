"""Replay the host and geometry decisions for all saved exceptions to the Z frontier."""
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from parquet_decode_host import (check_decoration, fingerprint, geometry_replay, parse_host,
                                project_code, resolve)
from parquet_icosa_archive import (ARCHIVE, DEGREES, PlacementFinder, check_negative, decoration,
                                 only_host_matcher)
from parquet_host_intrinsic_bends import PACKETS, replay as replay_bend
from pp60_exhaust.flowers_archive import FINISH, PENDING, SEARCH
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1] / 'output'
PUBLIC = ROOT / 'parquet-host-decoder'


@lru_cache(maxsize=10)
def source(path):
    raw = (ROOT/path).read_bytes()
    return json.loads(gzip.decompress(raw)), hashlib.sha256(raw).hexdigest()


def pending_sources():
    finish, _ = source(FINISH)
    manifest, _ = source(PENDING)
    for uid in finish['open_map_ids']:
        pointer = manifest['maps'][uid]
        path = SEARCH/pointer['source']
        data, sha = source(path)
        assert sha == pointer['sha256']
        candidates = data['supplemental_candidates'] if 'supplemental_candidates' in data else data['result']['disks']['candidates']
        raw = candidates[uid]['faces']
        vertices = {v:i for i,v in enumerate(sorted({v for ring,_ in raw for v in ring}))}
        facets = [([vertices[v] for v in ring], [DEGREES[x] for x in angles]) for ring,angles in raw]
        assert fingerprint(project_code(facets)) == uid
        yield uid, path, sha, facets


def run(timeout):
    host = parse_host('icosahedron')
    records = {}
    with gzip.open(PACKETS, 'rt') as stream:
        packets = json.load(stream)
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as tmp, PlacementFinder(host) as finder:
        checker = only_host_matcher(Path(tmp),archive,'K}iWBDRIol@r')
        for uid,path,sha,facets in pending_sources():
            witness, _ = finder.find(facets)
            row = dict(source=str(path),sha256=sha,vertices=1+max(max(r) for r,_ in facets),
                       host_witness=witness)
            if witness is None:
                assert check_negative(facets,host,checker)
            else:
                check_decoration(host,decoration(host,facets,witness))
                if uid in packets:
                    answer = replay_bend(uid, facets, packets[uid])
                else:
                    answer = resolve(facets, timeout)
                    if answer['status'] != 'pending':
                        geometry_replay(dict(facets=facets,geometry=answer),timeout)
                row['geometry']=answer
                print(uid[:12],answer['status'],answer['method'],flush=True)
            records[uid]=row
    if set(packets) != {uid for uid, row in records.items() if row['host_witness'] is not None}:
        raise ValueError("saved bend packet does not match positive host tests")
    return dict(host_graph6='K}iWBDRIol@r',exception_list=str(FINISH),
                exception_list_sha256=source(FINISH)[1],geometry_timeout_ms=timeout, maps=records)


if __name__=='__main__':
    payload=run(100)
    (PUBLIC/'icosahedron-saved-exceptions.json').write_text(json.dumps(payload,indent=2)+'\n')
