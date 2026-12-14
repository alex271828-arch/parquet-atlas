#!/usr/bin/env python3
"""Save native disk-gram candidates as they are discovered in disjoint work units."""
import argparse
import asyncio
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import signal
import sys
import time

from parquet_az345_prototype import parse_disk_summary

TRAILER = re.compile(rb'AZ345_END advance=(\d+) deferred=(\d+)\n')


class Census:
    def __init__(self, args, log):
        self.args = args
        self.log = log
        self.vertices = args.first
        self.archive = None
        self.processes = set()
        self.advance = 0
        self.deferred = 0
        self.base = 0
        self.done = 0
        self.totals = {}
        self.started = time.monotonic()
        self.env = {k: v for k, v in os.environ.items() if not k.startswith('AZ345_')}
        self.env.update(AZ345_KEEP='1', AZ345_STREAM_TRAILER='1', AZ345_SPLIT_DEPTH=str(args.split_depth))
        # Publish even an isolated result promptly when a native shard is long-lived.
        stdbuf = shutil.which('stdbuf')
        self.command = ([stdbuf, '-oL'] if stdbuf else []) + [str(args.binary)]

    def report(self, state, detail=''):
        if self.archive is not None:
            self.archive.flush()
            os.fsync(self.archive.fileno())
        now = datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
        saved = self.advance + self.deferred
        self.log.write(
            f'{now} {state} saved={saved:,} advance={self.advance:,} deferred={self.deferred:,} '
            f'V={self.vertices} saved_at_V={saved-self.base:,} '
            f'shards={self.done}/{self.args.shards} ({100*self.done/self.args.shards:.1f}%) '
            f'active={len(self.processes)}/{self.args.workers} elapsed={time.monotonic()-self.started:.0f}s'
            + (f' {detail}' if detail else '') + '\n')
        self.log.flush()

    async def monitor(self):
        while True:
            await asyncio.sleep(self.args.progress_seconds)
            self.report('running')

    async def shard(self, residue):
        process = await asyncio.create_subprocess_exec(
            *self.command, str(self.vertices), str(residue), str(self.args.shards), 'gram',
            stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE, env=self.env)
        self.processes.add(process)
        diagnostic = asyncio.create_task(process.stderr.read())
        received = {'advance': 0, 'deferred': 0}
        trailer = None
        try:
            while True:
                line = await process.stdout.readline()
                if not line:
                    break
                if trailer is not None or not line.endswith(b'\n'):
                    raise ValueError('data after trailer or truncated candidate')
                if line.startswith(b'AZ345_END '):
                    match = TRAILER.fullmatch(line)
                    if not match:
                        raise ValueError('malformed closing trailer')
                    trailer = dict(zip(received, map(int, match.groups())))
                    continue
                if line.startswith(b'advance '):
                    status = 'advance'
                elif line.startswith(b'deferred '):
                    status = 'deferred'
                else:
                    raise ValueError('invalid candidate record')
                self.archive.write(line)
                received[status] += 1
                if status == 'advance':
                    self.advance += 1
                else:
                    self.deferred += 1
            message = (await diagnostic).decode(errors='replace')
            if await process.wait():
                raise RuntimeError(message.strip() or f'program exited {process.returncode}')
            row = parse_disk_summary(message, self.vertices, 'disk-gram', residue, self.args.shards)
            if trailer != received or any(received[k] != row[k] for k in received):
                raise ValueError(f'saved counts {received} disagree with trailer {trailer} '
                                 f'or native summary {(row["advance"], row["deferred"])}')
            for key, value in row.items():
                self.totals[key] = self.totals.get(key, 0) + value
            self.done += 1
        except (OSError, ValueError, RuntimeError) as exc:
            raise RuntimeError(f'V={self.vertices} shard {residue}/{self.args.shards}: {exc}') from exc
        finally:
            if process.returncode is None:
                try:
                    process.kill()
                except ProcessLookupError:
                    pass
                # After cancellation the stdout pipe may be full. Drain it before
                # reaping the subprocess; its output will not enter the archive.
                await process.stdout.read()
                await process.wait()
            await diagnostic
            self.processes.discard(process)

    async def stratum(self):
        self.done = 0
        self.base = self.advance + self.deferred
        self.totals = {}
        pending = iter(range(self.args.shards))

        async def worker():
            for residue in pending:
                await self.shard(residue)

        name = f'v{self.vertices:02}'
        with (self.args.output / (name + '.candidates')).open('xb', buffering=256*1024) as archive:
            self.archive = archive
            tasks = []
            try:
                self.report('starting')
                tasks = [asyncio.create_task(worker())
                         for _ in range(min(self.args.workers, self.args.shards))]
                group = asyncio.gather(*tasks)
                watch = asyncio.create_task(self.monitor())
                tasks.append(watch)
                try:
                    # A reporting or storage failure must also stop native workers.
                    done, _ = await asyncio.wait([group, watch], return_when=asyncio.FIRST_COMPLETED)
                    for future in done:
                        future.result()
                finally:
                    for task in tasks:
                        task.cancel()
                    await asyncio.gather(group, *tasks, return_exceptions=True)
                if self.done != self.args.shards:
                    raise RuntimeError('missing completed shards')
                self.report('stratum-complete')
                with (self.args.output / (name + '.summary.json')).open('x') as summary:
                    json.dump(dict(vertices=self.vertices, shards=self.done, **self.totals), summary)
                    summary.write('\n')
            finally:
                archive.flush()
                os.fsync(archive.fileno())
                self.archive = None

    async def run(self):
        task = asyncio.current_task()
        loop = asyncio.get_running_loop()
        for sig in (signal.SIGTERM, signal.SIGINT):
            loop.add_signal_handler(sig, task.cancel)
        try:
            for self.vertices in range(self.args.first, self.args.last+1):
                await self.stratum()
            self.report('complete')
        except BaseException as exc:
            self.report('incomplete', str(exc).replace('\n',' ')[:2000] or type(exc).__name__)
            raise


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--binary', required=True, type=Path)
    p.add_argument('--first', required=True, type=int)
    p.add_argument('--last', required=True, type=int)
    p.add_argument('--workers', required=True, type=int)
    p.add_argument('--shards', required=True, type=int)
    p.add_argument('--split-depth', type=int, default=4, help='disk face depth for residue splitting')
    p.add_argument('--output', required=True, type=Path, help='new directory for this run')
    p.add_argument('--progress-seconds', type=float, default=10)
    args = p.parse_args()
    if not (4 <= args.first <= args.last <= 60 and
            1 <= args.workers <= args.shards <= 2**31-1 and 1 <= args.split_depth <= 10
            and args.progress_seconds > 0):
        p.error('require 4 <= first <= last <= 60, 1 <= workers <= shards, '
                'split depth 1..10 and a positive progress period')
    args.binary = args.binary.resolve(strict=True)
    if not args.binary.is_file() or not os.access(args.binary, os.X_OK):
        p.error('binary must be executable')
    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output / 'progress.log').open('x') as log:
        asyncio.run(Census(args, log).run())


if __name__ == '__main__':
    try:
        main()
    except (OSError, RuntimeError, asyncio.CancelledError) as exc:
        sys.exit(str(exc) or 'cancelled')
