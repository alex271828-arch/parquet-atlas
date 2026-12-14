"""Generate closed corner-labelled spherical maps on T,R,P,A,Z up to reflection.

Example: python3.10 research/parquet_az345_raw.py --min-vertices 4 --max-vertices 7
Each (vertex count, plantri residue) is an independent atomic shard. Use the same
plantri program and modulus throughout a set of shards. Fix --mod and run each
--res in range(mod) exactly once. Completed shards are skipped on restart.
"""
import argparse
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import time
from collections import Counter
from pathlib import Path

from parquet_c20_collar import code


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PLANTRI = shutil.which('plantri') or str(Path.home() / 'Downloads/plantri55/plantri')
QUADS = tuple(sorted({(4, 4, 4, 4)} | {
    word[i:] + word[:i] for word in ((3, 6, 3, 6), (3, 3, 6, 6)) for i in range(4)
}))
ANGLE = {3: 60, 4: 90, 5: 108, 6: 120}
VERSION = 1


def read_planar_code(stream, n):
    if stream.read(15) != b'>>planar_code<<':
        raise ValueError('Missing planar_code header')
    while size := stream.read(1):
        if size[0] != n:
            raise ValueError('Unexpected vertex count in planar_code stream')
        rings = []
        for _ in range(n):
            ring = []
            while True:
                entry = stream.read(1)
                if not entry:
                    raise ValueError('Incomplete planar_code record')
                if entry == b'\0':
                    break
                ring.append(entry[0] - 1)
            rings.append(tuple(ring))
        yield rings


def facial_cycles(rings):
    follow = {(a, b): (b, ring[(j + 1) % len(ring)])
              for b, ring in enumerate(rings) for j, a in enumerate(ring)}
    seen = set()
    faces = []
    for dart in follow:
        if dart in seen:
            continue
        current = dart
        cycle = []
        while current not in seen:
            cycle.append(current[0])
            seen.add(current)
            current = follow[current]
        assert current == dart and len(set(cycle)) == len(cycle)
        faces.append(tuple(cycle))
    assert len(rings) - len(follow) // 2 + len(faces) == 2
    return faces


def vertex_permutations(rings):
    """An oriented root edge and a common choice of cyclic sense determine a map."""
    n = len(rings)
    indexes = [{w:j for j,w in enumerate(ring)} for ring in rings]
    root = min(range(n), key=lambda i: sum(len(r) == len(rings[i]) for r in rings))
    neighbor = rings[root][0]
    for u, target_ring in enumerate(rings):
        if len(target_ring) != len(rings[root]):
            continue
        for v in target_ring:
            if len(rings[v]) != len(rings[neighbor]):
                continue
            for sign in (1,-1):
                perm = {root:u, neighbor:v}
                image = {u,v}
                queue = [(root,neighbor), (neighbor,root)]
                valid = True
                for old, anchor in queue:
                    dest = perm[old]
                    order = rings[dest]
                    k = indexes[dest][perm[anchor]]
                    j = indexes[old][anchor]
                    for i, x in enumerate(rings[old]):
                        y = order[(k + sign*(i-j)) % len(order)]
                        if x in perm:
                            if perm[x] != y:
                                valid = False
                                break
                        elif y in image or len(rings[x]) != len(rings[y]):
                            valid = False
                            break
                        else:
                            perm[x] = y
                            image.add(y)
                            queue.append((x,old))
                    if not valid:
                        break
                if valid:
                    assert len(perm) == n
                    yield perm


def quad_actions(rings, quads):
    """Precompute each induced action as target slot -> source and word transform."""
    where = {frozenset(q):i for i,q in enumerate(quads)}
    unique = set()
    for perm in vertex_permutations(rings):
        action = [None]*len(quads)
        for i,q in enumerate(quads):
            moved = tuple(perm[x] for x in q)
            j = where[frozenset(moved)]
            order = [moved.index(x) for x in quads[j]]
            words = tuple(QUADS.index(tuple(w[k] for k in order)) for w in QUADS)
            action[j] = (i,words)
        unique.add(tuple(action))
    identity = tuple((i,tuple(range(len(QUADS)))) for i in range(len(quads)))
    unique.remove(identity)
    return sorted(unique)


def labelled_maps(rings):
    faces = facial_cycles(rings)
    quads = [f for f in faces if len(f) == 4]
    assert all(len(f) in (3,4,5) for f in faces)
    # Include the smallest possible angle on every still-unassigned quadrangle.
    totals = [0]*len(rings)
    for f in faces:
        angle = 60 if len(f)==4 else ANGLE[len(f)]
        for x in f:
            totals[x] += angle
    if max(totals) >= 360:
        return
    order = sorted(range(len(quads)),key=lambda i:-sum(totals[x] for x in quads[i]))
    quads = [quads[i] for i in order]
    actions = quad_actions(rings, quads) if quads else []
    indices = {f:i for i,f in enumerate(quads)}
    colors = [-1]*len(quads)
    deltas = [tuple(ANGLE[k]-60 for k in w) for w in QUADS]
    def canonical_prefix(limit):
        for action in actions:
            for j in range(limit):
                source, words = action[j]
                if source >= limit:
                    break
                difference = colors[j] - words[colors[source]]
                if difference > 0:
                    return False
                if difference < 0:
                    break
        return True
    def visit(i):
        if i==len(quads):
            yield [(f,QUADS[colors[indices[f]]] if len(f)==4 else (len(f),)*len(f)) for f in faces]
            return
        f = quads[i]
        for label, ds in enumerate(deltas):
            if any(totals[x]+d>=360 for x,d in zip(f,ds)):
                continue
            colors[i] = label
            if canonical_prefix(i+1):
                for x,d in zip(f,ds):
                    totals[x] += d
                yield from visit(i+1)
                for x,d in zip(f,ds):
                    totals[x] -= d
        colors[i] = -1
    yield from visit(0)


def file_digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def run_shard(args, n, generator_hash):
    name = f'v{n:02d}' if args.mod==1 else f'v{n:02d}-r{args.res:05d}-m{args.mod:05d}'
    path = args.output/(name+'.jsonl.gz')
    manifest = args.output/(name+'.done.json')
    lock = args.output/(name+'.lock')
    identity = dict(version=VERSION, vertices=n, residue=args.res,
                    modulus=args.mod, plantri_sha256=generator_hash)
    with lock.open('a') as guard:
        fcntl.flock(guard.fileno(),fcntl.LOCK_EX)
        if manifest.exists():
            with manifest.open() as stream:
                prior = json.load(stream)
            if any(prior[k]!=v for k,v in identity.items()) or prior['sha256']!=file_digest(path):
                raise ValueError(f'Shard fingerprint mismatch at {manifest}')
            print(f'{name} already complete ({prior["raw_maps"]} candidates)',flush=True)
            return
        cmd = [str(args.plantri),'-pf5',str(n)]
        if args.mod>1:
            cmd.append(f'{args.res}/{args.mod}')
        start = time.monotonic()
        graphs = degree_ok = productive = 0
        families = Counter()
        # The manifest is the commit marker. Interrupted shards restart in a new file.
        with tempfile.TemporaryDirectory(dir=args.output,prefix='.'+name+'-') as tmp:
            tmp = Path(tmp)
            output = tmp/path.name
            with output.open('wb') as raw, gzip.GzipFile(fileobj=raw,mode='wb',filename='',mtime=0,compresslevel=3) as dest:
                with tempfile.TemporaryFile() as log:
                    proc = subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log)
                    try:
                        assert proc.stdout is not None
                        for rings in read_planar_code(proc.stdout,n):
                            graphs += 1
                            if any(len(r)>5 for r in rings):
                                continue
                            degree_ok += 1
                            found = False
                            for fs in labelled_maps(rings):
                                corners = [w for _,w in fs if len(w)==4]
                                has_a = any(w[0]==w[2] and w[0]!=w[1] for w in corners)
                                has_z = any(w[0]!=w[2] for w in corners)
                                families['AZ' if has_a and has_z else 'A' if has_a else 'Z' if has_z else 'constant'] += 1
                                row = dict(id=code(fs),faces=fs)
                                dest.write((json.dumps(row,separators=(',',':'))+'\n').encode('ascii'))
                                found = True
                            productive += found
                        if proc.wait()!=0:
                            log.seek(0)
                            raise RuntimeError(log.read().decode(errors='replace'))
                    finally:
                        proc.stdout.close()
                        if proc.poll() is None:
                            proc.kill()
                            proc.wait()
            result = dict(identity, command=cmd, graphs_generated=graphs,
                          graphs_in_degree_bounds=degree_ok, graphs_with_candidates=productive,
                          raw_maps=sum(families.values()), face_families=families,
                          elapsed_seconds=round(time.monotonic()-start,3),sha256=file_digest(output))
            (tmp/manifest.name).write_text(json.dumps(result,indent=2)+'\n')
            os.replace(output,path)
            os.replace(tmp/manifest.name,manifest)
        print(f'{name} {sum(families.values())} candidates on {productive} maps',flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--min-vertices',type=int,required=True)
    p.add_argument('--max-vertices',type=int,required=True)
    p.add_argument('--res',type=int,default=0)
    p.add_argument('--mod',type=int,default=1)
    p.add_argument('--plantri',type=Path,default=Path(DEFAULT_PLANTRI))
    p.add_argument('--output',type=Path,default=ROOT/'output/parquet-az345/raw')
    args = p.parse_args()
    if not 4<=args.min_vertices<=args.max_vertices<=60 or not 0<=args.res<args.mod:
        p.error('Require 4 <= min <= max <= 60 and 0 <= res < mod.')
    args.output.mkdir(parents=True,exist_ok=True)
    generator_hash = file_digest(args.plantri)
    for n in range(args.min_vertices,args.max_vertices+1):
        run_shard(args,n,generator_hash)


if __name__=='__main__':
    main()
