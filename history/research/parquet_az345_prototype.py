#!/usr/bin/env python3
"""Build and run the count-only AZ345 census prototypes on macOS or Linux.

    python3 research/parquet_az345_prototype.py build
    python3 research/parquet_az345_prototype.py run 8 --mode metric --workers 4
    python3 research/parquet_az345_prototype.py run 6 --mode disk-length --workers 4

Each worker returns only counters. The final JSON line totals all residues.
Closed-map totals count each accepted map once. Disk traversal counters also
include work on prefixes that each parallel residue must visit.
"""
import argparse
import asyncio
import fcntl
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
DEFAULT_BIN = HERE.parent / 'tmp/parquet-az345-prototype/bin'
VENDOR = HERE / 'vendor/plantri55'
HOST_COUNTERS = ('hosts', 'productive', 'accepted', 'constant', 'A', 'Z', 'AZ',
                 'nodes', 'z_pruned', 'z_pruned_early')
METRIC_COUNTERS = ('reject_length', 'reject_gram', 'advance', 'deferred')
DISK_COUNTERS = ('nodes', 'rooted', 'accepted', 'z_cut', 'z_open', 'length_cut', 'length_open')
GRAM_MODES = ('disk-gram', 'disk-gram-metric','disk-gram-linear')
GRAM_COUNTERS = ('star_cut', 'star_open', 'direction_cut', 'direction_open', 'proportional_gram_open')
MODES = ('raw', 'angular', 'metric', 'host-gram', 'disk-raw', 'disk-angular', 'disk-length', 'disk-staged', 'disk-metric', *GRAM_MODES)


def stale(target, inputs):
    return not target.is_file() or any(
        path.stat().st_mtime_ns > target.stat().st_mtime_ns for path in inputs)


def binary_for(directory, mode):
    if mode.startswith('disk-'):
        return directory / 'disks'
    return directory / ('hosts-filter' if mode in ('metric','host-gram') else 'hosts')


def build(directory, modes):
    directory.mkdir(parents=True, exist_ok=True)
    cc = shlex.split(os.environ.get('CC') or 'cc')
    cxx = shlex.split(os.environ.get('CXX') or 'c++')
    source = VENDOR / 'plantri.c'
    plugin = HERE / 'parquet_az345_native_plugin.c'
    obj = directory / 'plantri.o'
    consumer = HERE / 'parquet_az345_native.cpp'
    table = [HERE/'parquet_az345_zrings.hpp', HERE/'parquet_az345_zrings.inc']
    host_modes = [mode for mode in modes if not mode.startswith('disk-')]
    # Protect simultaneous invocations and publish only completed build products.
    with (directory/'.build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        with tempfile.TemporaryDirectory(dir=directory) as temp:
            tmp = Path(temp)
            if host_modes and stale(obj, [source, plugin, Path(__file__)]):
                subprocess.run(cc + ['-O3', '-std=c11', '-DMAXN=60',
                               '-DPLUGIN="parquet_az345_native_plugin.c"', '-I', str(HERE),
                               '-c', str(source), '-o', str(tmp/obj.name)], check=True)
                (tmp/obj.name).replace(obj)
            for mode in host_modes:
                metric = mode in ('metric','host-gram')
                binary = binary_for(directory, mode)
                deps = [obj, consumer, HERE/'parquet_az345_host_hinges.hpp', *table]
                flags = []
                if metric:
                    deps.append(HERE/'parquet_az345_native_filter.hpp')
                    flags.append('-DAZ345_FILTER')
                if stale(binary, deps):
                    subprocess.run(cxx + ['-O3', '-std=c++17', *flags, str(consumer),
                                   str(obj), '-o', str(tmp/binary.name)], check=True)
                    (tmp/binary.name).replace(binary)
            if len(modes) != len(host_modes):
                binary = directory/'disks'
                disk_source = HERE/'parquet_az345_disk.cpp'
                deps = [disk_source, HERE/'parquet_small_z_3355_cap_census.cpp',
                        HERE/'parquet_small_z_3355_cap_wing_filter.hpp',
                        HERE/'parquet_az345_native_filter.hpp', HERE/'parquet_az345_partial_gram.hpp',
                        HERE/'parquet_az345_direction_gram.hpp',
                        *table, Path(__file__)]
                if stale(binary, deps):
                    subprocess.run(cxx + ['-O3', '-std=c++17', str(disk_source), '-o',
                                          str(tmp/binary.name)], check=True)
                    (tmp/binary.name).replace(binary)


def fields(lines, prefix, required):
    matches = [line for line in lines if line.startswith(prefix+' ')]
    if len(matches) != 1:
        raise ValueError(f'expected one {prefix} summary, found {len(matches)}')
    result = {}
    for token in matches[0].split()[1:]:
        key, separator, value = token.partition('=')
        if not separator or key in result:
            raise ValueError(f'malformed {prefix} field {token!r}')
        result[key] = value
    if set(result) != set(required):
        raise ValueError(f'{prefix} summary fields differ: {set(result)^set(required)}')
    return result


def counts(record, keys):
    result = {}
    for key in keys:
        value = record[key]
        if not value.isascii() or not value.isdigit():
            raise ValueError(f'invalid {key} count {value!r}')
        result[key] = int(value)
    return result


def append_metric(lines, total, enabled):
    if enabled:
        metric = counts(fields(lines, 'AZ345_FILTER', METRIC_COUNTERS), METRIC_COUNTERS)
        if sum(metric.values()) != total['accepted']:
            raise ValueError('metric verdicts do not partition the accepted maps')
        total.update(metric)
    elif any(line.startswith('AZ345_FILTER ') for line in lines):
        raise ValueError('unexpected metric filter summary')


def parse_summary(output, n, mode, residue, shards):
    lines = output.splitlines()
    raw = mode == 'raw'
    required = (*HOST_COUNTERS, 'vertices', 'residue', 'modulus', 'z_pruning', 'seconds')
    if raw:
        required += ('raw',)
    if mode == 'host-gram':
        required += ('hinge_pruned','hinge_pruned_early')
    host = fields(lines, 'AZ345', required)
    total = counts(host, HOST_COUNTERS)
    seconds = float(host['seconds'])
    if (host['vertices'] != str(n) or host['residue'] != str(residue) or
            host['modulus'] != str(shards) or host['z_pruning'] != str(int(not raw))
            or not math.isfinite(seconds) or seconds < 0):
        raise ValueError('stratum, residue, pruning mode, or elapsed time inconsistent')
    if (sum(total[k] for k in ('constant', 'A', 'Z', 'AZ')) != total['accepted']
            or total['productive'] > min(total['accepted'], total['hosts'])
            or total['z_pruned_early'] > total['z_pruned']
            or total['accepted'] > total['nodes']):
        raise ValueError('host summary counts inconsistent')
    if raw and (counts(host, ('raw',))['raw'] != total['accepted'] or total['z_pruned']):
        raise ValueError('unpruned summary counts inconsistent')
    if mode == 'host-gram':
        total.update(counts(host, ('hinge_pruned','hinge_pruned_early')))
        if total['hinge_pruned_early'] > total['hinge_pruned']:
            raise ValueError('hinge summary counts inconsistent')
    append_metric(lines, total, mode in ('metric','host-gram'))
    return total


def parse_disk_summary(output, n, mode, residue, shards):
    lines = output.splitlines()
    counters = DISK_COUNTERS + (GRAM_COUNTERS if mode in GRAM_MODES else ())
    if mode == 'disk-gram-linear':
        counters += ('linear_gram_open',)
    record = fields(lines, 'AZ345_DISK', (*counters, 'vertices',
                    'mode', 'residue', 'modulus'))
    if (record['vertices'] != str(n) or record['mode'] != mode[5:]
            or record['residue'] != str(residue) or record['modulus'] != str(shards)):
        raise ValueError('disk stratum, mode or residue inconsistent')
    total = counts(record, counters)
    if (total['accepted'] > total['rooted'] or total['z_open'] > total['z_cut']
            or total['length_open'] > total['length_cut']
            or (mode == 'disk-raw' and total['z_cut'])
            or (mode in ('disk-raw','disk-angular') and total['length_cut'])):
        raise ValueError('disk summary counts inconsistent')
    if mode in GRAM_MODES and (total['star_cut'] < total['star_open'] or
                              total['direction_cut'] < total['direction_open']):
        raise ValueError('partial Gram summary counts inconsistent')
    append_metric(lines, total, mode in ('disk-staged','disk-metric',*GRAM_MODES))
    return total


async def run(args):
    n, mode = args.vertices, args.mode
    shards = args.shards or 4*args.workers
    worker_count = min(args.workers, shards)
    binary = binary_for(args.bin_dir, mode)
    disk = mode.startswith('disk-')
    # In particular, inherited diagnostic flags must never enable record output.
    env = {k:v for k,v in os.environ.items() if not k.startswith('AZ345_')}
    if mode == 'raw':
        env['AZ345_NO_Z_PRUNE'] = '1'
    if mode == 'host-gram':
        env['AZ345_HOST_HINGES'] = '1'
    keys = DISK_COUNTERS if disk else HOST_COUNTERS
    if mode in GRAM_MODES:
        keys += GRAM_COUNTERS
    if mode == 'disk-gram-linear':
        keys += ('linear_gram_open',)
    if mode == 'host-gram':
        keys += ('hinge_pruned','hinge_pruned_early')
    if mode in ('metric','host-gram','disk-staged','disk-metric',*GRAM_MODES):
        keys += METRIC_COUNTERS
    totals = dict.fromkeys(keys, 0)
    work = iter(range(shards))
    done = 0
    start = time.monotonic()

    async def worker():
        nonlocal done
        for residue in work:
            arguments = ([str(n), str(residue), str(shards), mode[5:]] if disk
                         else ['-pf5u', str(n), f'{residue}/{shards}'])
            proc = await asyncio.create_subprocess_exec(
                str(binary), *arguments,
                stdout=subprocess.DEVNULL, stderr=asyncio.subprocess.PIPE, env=env)
            try:
                _, stderr = await proc.communicate()
            finally:
                if proc.returncode is None:
                    try:
                        proc.kill()
                    except ProcessLookupError:
                        pass
                    await proc.wait()
            diagnostic = stderr.decode(errors='replace')
            if proc.returncode:
                raise RuntimeError(f'shard {residue}/{shards} exited {proc.returncode}: {diagnostic}')
            try:
                row = (parse_disk_summary(diagnostic, n, mode, residue, shards) if disk
                       else parse_summary(diagnostic, n, mode, residue, shards))
            except ValueError as exc:
                raise RuntimeError(f'shard {residue}/{shards}: {exc}\n{diagnostic}') from exc
            for key in keys:
                totals[key] += row[key]
            done += 1

    async def progress():
        while True:
            await asyncio.sleep(args.progress_seconds)
            print(f'{done}/{shards} shards ({100*done/shards:.1f}%) finished; '
                  f'{totals["accepted"]:,} accepted in those shards', file=sys.stderr, flush=True)

    workers = [asyncio.create_task(worker()) for _ in range(worker_count)]
    monitor = asyncio.create_task(progress()) if args.progress_seconds else None
    try:
        await asyncio.gather(*workers)
    finally:
        tasks = workers + ([monitor] if monitor else [])
        for task in tasks:
            task.cancel()
        await asyncio.gather(*tasks, return_exceptions=True)
    if done != shards:
        raise RuntimeError(f'only {done} of {shards} shards completed')
    print(json.dumps(dict(vertices=n, mode=mode, workers=worker_count, shards=done,
                          **totals, wall_seconds=round(time.monotonic()-start, 6))), flush=True)


def cpu_count():
    if hasattr(os, 'sched_getaffinity'):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest='action', required=True)
    compile_cmd = commands.add_parser('build', help='compile all three native executables')
    launch = commands.add_parser('run', help='count a single vertex stratum after an incremental build')
    for cmd in (compile_cmd, launch):
        cmd.add_argument('--bin-dir', type=Path, default=DEFAULT_BIN)
    launch.add_argument('vertices', type=int, help='number of vertices, from 4 to 60')
    launch.add_argument('--mode', choices=MODES, default='metric')
    launch.add_argument('--workers', type=int, default=cpu_count(), help='simultaneous native processes')
    launch.add_argument('--shards', type=int, help='number of disjoint residues (default 4 per worker)')
    launch.add_argument('--progress-seconds', type=int, default=30, help='shard progress interval; 0 silences it')
    args = parser.parse_args()
    args.bin_dir = args.bin_dir.resolve()
    if args.action == 'build':
        build(args.bin_dir, ('angular','metric','disk-angular'))
        for name in ('hosts','hosts-filter','disks'):
            print(args.bin_dir/name)
        return
    if (not 4 <= args.vertices <= 60 or args.workers < 1 or args.progress_seconds < 0
            or not 1 <= (4*args.workers if args.shards is None else args.shards) <= 2**31-1):
        parser.error('vertices must be 4..60, workers and shards positive, shards within int32, progress >= 0')
    build(args.bin_dir, (args.mode,))
    asyncio.run(run(args))


if __name__ == '__main__':
    try:
        main()
    except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
