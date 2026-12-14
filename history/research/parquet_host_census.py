"""Enumerate five-face PP types for a sphere triangulation on at most 12 sites.

Example from the project root:
  python3.10 research/parquet_host_census.py icosahedron --first 12 --last 12 \
      --work tmp/ico-replay --workers 3 --shards 9 --geometry-timeout-ms 300

Omitting the order range requests every possible original vertex count. The
project's checked ordinary/conditional-face and rooted-trapezoid catalogues
are inputs. Each positive type at the specified order must also occur in
the generated host-compatible angular stream. With a time limit the report
explicitly lists unresolved maps. The smaller independent general-purpose
decoder parquet_decode_host.py can also search without rooted catalogues.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import networkx as nx

from parquet_decode_host import parse_host
from parquet_host_frontier import run as classify_order
from parquet_host_shell_shards import replace_json

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("host", help="icosahedron or triangulation in graph6 format")
    parser.add_argument("--first", type=int, default=4)
    parser.add_argument("--last", type=int)
    parser.add_argument("--work", type=Path, required=True, help="directory for replayable order and shard files")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--geometry-timeout-ms", type=int)
    args = parser.parse_args()
    graph = parse_host(args.host)
    code = nx.to_graph6_bytes(graph,header=False).strip().decode()
    limit = 5*len(graph)
    last = args.last if args.last is not None else limit
    if not 4 <= args.first <= last <= limit:
        parser.error(f"requested range must lie in 4..{limit}")
    if min(args.shards,args.workers) < 1 or (args.geometry_timeout_ms is not None and args.geometry_timeout_ms <= 0):
        parser.error("worker, shard and timeout values must be positive")
    # Different labelled hosts may use different placements of the same map.
    folder = args.work/hashlib.sha256(code.encode()).hexdigest()[:16]
    folder.mkdir(parents=True,exist_ok=True)
    complete, positives, undecided = [], [], []
    for n in range(args.first,last+1):
        prefix = folder/f"v{n:02d}"
        stream = prefix.with_suffix(".candidates")
        meta = prefix.with_suffix(".screen.json")
        subprocess.run([sys.executable, str(HERE/"parquet_host_shell_shards.py"), code, str(n),
                        "--workers",str(args.workers),"--shards",str(args.shards),
                        "--shard-dir",str(folder/f"v{n:02d}-shards-{args.shards}"),
                        "--candidates",str(stream),"-o",str(meta)], check=True)
        report = classify_order(stream,meta,args.geometry_timeout_ms)
        replace_json(prefix.with_suffix(".types.json"),report)
        positives.extend(report["types"])
        undecided.extend(uid for uid,row in report["unregistered"].items() if row["geometry"]["status"]=="pending")
        if not report["pending"]:
            complete.append(n)
        print(f"{n} vertices: {report['realized']} realized, {report['pending']} undecided",flush=True)
    census = dict(host_graph6=code, first=args.first,last=last,
                  scope_fully_decided=not undecided,
                  host_fully_decided=(args.first==4 and last==limit and not undecided),
                  completed_orders=complete, realized_types=sorted(positives), pending_types=sorted(undecided))
    replace_json(folder/f"census-{args.first}-{last}.json",census)


if __name__ == "__main__":
    main()
