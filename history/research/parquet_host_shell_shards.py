"""Checkpoint and combine disjoint plantri residue searches for a physical order.

Each completed residue is tied to the source files, scope, count and SHA-256 of
its complete candidate stream. A repeated invocation verifies and reuses it.
The aggregate uses exactly the same format as the unsharded shell screen.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

from parquet_decode_host import parse_host
import networkx as nx

HERE=Path(__file__).resolve().parent


def sha256(path):
    digest=hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda:source.read(1024*1024),b''):
            digest.update(block)
    return digest.hexdigest()


def replace_json(path,data):
    with NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as target:
        json.dump(data,target,indent=2)
        target.write('\n')
    Path(target.name).replace(path)


def run(args):
    if args.shards<1 or args.workers<1:
        raise ValueError("shards and workers must be positive")
    args.shard_dir.mkdir(parents=True,exist_ok=True)
    host_code=nx.to_graph6_bytes(parse_host(args.host),header=False).strip().decode()
    sources={str(path):sha256(HERE/path) for path in map(Path,[
        'parquet_host_shell_screen.py','parquet_host_shell_screen.cpp','parquet_icosa_archive.cpp',
        'parquet_host_vertex_shell.py','parquet_host_folds.py','vendor/plantri55/plantri.c'])}
    scope=dict(host_graph6=host_code,vertices=args.vertices,shards=args.shards,sources=sources)
    def process(i):
        name=f'{i:05d}-of-{args.shards:05d}'
        stream=args.shard_dir/(name+'.candidates')
        manifest=args.shard_dir/(name+'.json')
        if manifest.exists():
            meta=json.loads(manifest.read_text())
            if (meta['shard_scope']==scope and meta['residue']==i and stream.exists()
                    and sha256(stream)==meta['stream_sha256']):
                return meta,stream
        partial=stream.with_suffix('.partial')
        screen=manifest.with_suffix('.partial.json')
        cmd=[sys.executable,str(HERE/'parquet_host_shell_screen.py'),host_code,str(args.vertices),
             '--prefilter','--residue',f'{i}/{args.shards}','--candidates',str(partial),'-o',str(screen)]
        if args.plantri:
            cmd.extend(['--plantri',str(args.plantri)])
        subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
        meta=json.loads(screen.read_text())
        if (meta['host_graph6']!=host_code or meta['vertices']!=args.vertices
                or meta.get('residue',0)!=i or meta.get('modulus',1)!=args.shards):
            raise ValueError("shard's scope differs")
        meta.update(shard_scope=scope,stream_sha256=sha256(partial),residue=i,modulus=args.shards)
        partial.replace(stream)
        replace_json(manifest,meta)
        screen.unlink()
        return meta,stream
    start=monotonic()
    results={}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(process,i) for i in range(args.shards)]
        for future in as_completed(futures):
            row,path=future.result()
            results[row['residue']]=(row,path)
            print(f"{len(results)}/{args.shards} residues checked",flush=True)
    if any(sha256(HERE/path)!=digest for path,digest in sources.items()):
        raise RuntimeError("a screening source changed during the run; repeat the search")
    counts=Counter()
    shards=[]
    with NamedTemporaryFile(dir=args.candidates.parent,delete=False) as out:
        for i in range(args.shards):
            row,path=results[i]
            counts.update(row['counts'])
            with path.open('rb') as part:
                shutil.copyfileobj(part,out,1024*1024)
            shards.append(dict(residue=i,counts=row['counts'],stream_sha256=row['stream_sha256']))
    combined=Path(out.name)
    digest=sha256(combined)
    combined.replace(args.candidates)
    report=dict(vertices=args.vertices,host_graph6=host_code,elapsed_seconds=round(monotonic()-start,3),
                counts=counts,scope=row['scope'],shard_scope=scope,shards=shards,stream_sha256=digest)
    replace_json(args.output,report)
    print(json.dumps({k:report[k] for k in ('vertices','elapsed_seconds','counts','stream_sha256')}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('host')
    p.add_argument('vertices',type=int)
    p.add_argument('--shards',type=int,required=True)
    p.add_argument('--workers',type=int,required=True)
    p.add_argument('--shard-dir',type=Path,required=True)
    p.add_argument('--candidates',type=Path,required=True)
    p.add_argument('-o','--output',type=Path,required=True)
    p.add_argument('--plantri',type=Path)
    args=p.parse_args()
    args.shard_dir.mkdir(parents=True,exist_ok=True)
    with (args.shard_dir/'.run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        run(args)
