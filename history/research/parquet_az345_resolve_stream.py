#!/usr/bin/env python3
r"""Filter and resolve native AZ345 survivor records directly from stdin.

    set -o pipefail
    AZ345_KEEP=1 AZ345_STREAM_TRAILER=1 tmp/parquet-az345-prototype/bin/hosts-filter -pf5u 8 \
      | python3.10 research/parquet_az345_resolve_stream.py

Use one pipe per native shard. A trailer verifies counts by native status at
EOF. A plain AZ345_KEEP stream without a trailer requires --expect N. Keep
shell pipefail enabled so a failed producer also fails the pipeline. The
default output is a single JSON summary. With --emit-realized ids or maps,
only realized records go to stdout and the summary goes to stderr.
The realization verdict certifies a convex polyhedron with the given facial
angles and combinatorics. Parquet tile refinements require a separate proof.
"""
import argparse
import json
import re
import sys

from parquet_az345_filter import choose_lengths, filter_map
from parquet_az345_resolve import number, resolve
from parquet_small_z_3355_22_exact_lengths import coeff, numeric, sign, verdict

NATIVE = ('advance', 'deferred')
OUTCOMES = ('realized', 'excluded', 'open', 'reject_length', 'reject_gram', 'length_undecided')


def parse_faces(fields):
    faces = []
    links = {}
    for field in fields:
        corners = [item.split('/') for item in field.split(',')]
        if (not 3 <= len(corners) <= 5 or
                any(len(pair) != 2 or any(not x.isascii() or not x.isdecimal() for x in pair)
                    for pair in corners)):
            raise ValueError('malformed face field')
        ring, angles = zip(*((int(v), int(a)) for v, a in corners))
        if len(set(ring)) != len(ring) or max(ring) >= 60:
            raise ValueError('invalid face vertices')
        for j, x in enumerate(ring):
            before, after = ring[j - 1], ring[(j + 1) % len(ring)]
            link = links.setdefault(x, {})
            if before in link:
                raise ValueError('repeated directed edge')
            link[before] = after
        faces.append((ring, angles))
    darts = sum(map(len, links.values()))
    if len(faces) < 4 or 2 * (len(links) + len(faces) - 2) != darts:
        raise ValueError('incomplete or invalid closed map')
    for x, link in links.items():
        if len(link) < 3 or any(x not in links[y] for y in link) or set(link) != set(link.values()):
            raise ValueError('open or invalid vertex link')
        first = next(iter(link))
        current = link[first]
        length = 1
        while current != first:
            current = link[current]
            length += 1
        if length != len(link):
            raise ValueError('disconnected vertex link')
    seen = set()
    todo = [next(iter(links))]
    while todo:
        x = todo.pop()
        if x not in seen:
            seen.add(x)
            todo.extend(links[x])
    if len(seen) != len(links):
        raise ValueError('disconnected map')
    return faces


def run(source, args):
    native = dict.fromkeys(NATIVE, 0)
    outcomes = dict.fromkeys(OUTCOMES, 0)
    trailer = None
    total = 0
    for lineno, line in enumerate(source, 1):
        if trailer is not None:
            raise ValueError(f'line {lineno}: data after native trailer')
        if not line.endswith('\n'):
            raise ValueError(f'line {lineno}: truncated input')
        if line.startswith('AZ345_END '):
            match = re.fullmatch(r'AZ345_END advance=([0-9]+) deferred=([0-9]+)\n', line)
            if not match:
                raise ValueError(f'line {lineno}: malformed native trailer')
            trailer = dict(zip(NATIVE, map(int, match.groups())))
            continue
        fields = line.split()
        if not fields or fields[0] not in NATIVE:
            raise ValueError(f'line {lineno}: expected an advance or deferred record')
        if args.expect is not None and total >= args.expect:
            raise ValueError(f'line {lineno}: more input than --expect {args.expect}')
        try:
            faces = parse_faces(fields[1:])
            record = filter_map({'id': lineno, 'faces': faces})
            status = record['status']
            if status == 'advance':
                status = resolve(record, args.walk_nodes, args.solver_ms,
                                 not args.walk_only, export=False)['status']
            if status not in outcomes:
                raise ValueError(f'unrecognized outcome {status!r}')
            if fields[0] == 'advance' and status == 'reject_length':
                raise ValueError('Python infeasibility conflicts with native positive length witness')
            if status == 'realized' and args.emit_realized:
                from parquet_c20_collar import code
                key = code(faces)
                if args.emit_realized == 'ids':
                    print(key)
                else:
                    print(json.dumps({'id': key, 'faces': faces}, separators=(',', ':')))
        except Exception as exc:
            raise ValueError(f'line {lineno}: {exc}') from exc
        native[fields[0]] += 1
        outcomes[status] += 1
        total += 1
        # Keep the reference solver's memo tables bounded across long pipes.
        if total % 128 == 0:
            for cached in (choose_lengths, coeff, numeric, sign, verdict, number):
                cached.cache_clear()
    if trailer is None and args.expect is None:
        raise ValueError('missing native trailer; set AZ345_STREAM_TRAILER=1 or supply --expect')
    if trailer is not None and trailer != native:
        raise ValueError(f'native trailer {trailer} disagrees with received records {native}')
    if args.expect is not None and args.expect != total:
        raise ValueError(f'expected {args.expect} records, received {total}')
    return dict(records=total, native=native, outcomes=outcomes, native_trailer=trailer is not None)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--expect', type=int, help='require exactly this many survivor records')
    parser.add_argument('--walk-nodes', type=int, default=128)
    parser.add_argument('--solver-ms', type=int, default=1000, help='per-map fallback time, zero for unlimited')
    parser.add_argument('--walk-only', action='store_true', help='leave a stalled distance walk open')
    parser.add_argument('--emit-realized', choices=['ids', 'maps'], help='emit realized canonical IDs or maps')
    args = parser.parse_args()
    if args.walk_nodes < 0 or args.solver_ms < 0 or (args.expect is not None and args.expect < 0):
        parser.error('limits and expected count must be nonnegative')
    if not __debug__:
        parser.error('the reference solver requires Python assertions; remove -O or PYTHONOPTIMIZE')
    try:
        summary = run(sys.stdin, args)
    except ValueError as exc:
        parser.exit(2, f'{parser.prog}: {exc}\n')
    print(json.dumps(summary, separators=(',', ':')), file=sys.stderr if args.emit_realized else sys.stdout)


if __name__ == '__main__':
    main()
