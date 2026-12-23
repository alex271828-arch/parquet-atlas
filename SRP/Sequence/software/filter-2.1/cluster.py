"""Dynamic scheduling with a single journal writer on the coordinator."""
import base64
from collections import Counter, deque
import os
from pathlib import Path
from queue import Queue, Empty
import shlex
import subprocess
import sys
from threading import Thread
import time

import catalogue as cat
import wire

THREADS = ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
           'BLIS_NUM_THREADS','MKL_NUM_THREADS','RAYON_NUM_THREADS')
DEFAULTS = {'local': dict(workers=0)}


def launch(spec, hashes):
    limit = spec.get('workers', 0)
    if type(limit) is not int or limit < 0:
        raise ValueError('Invalid worker count')
    if 'host' not in spec:
        return [sys.executable, '-B', '-u', str(cat.ROOT/'worker.py'), str(limit)], None
    cmd = ['ssh', '-T', '-o', 'BatchMode=yes', '-o', 'StrictHostKeyChecking=yes',
           '-o', 'ForwardAgent=no',
           '-o', 'ConnectTimeout=12', '-o', 'ServerAliveInterval=20', '-o', 'ServerAliveCountMax=3']
    if spec.get('key'):
        cmd += ['-o', 'IdentitiesOnly=yes', '-i', str(Path(spec['key']).expanduser())]
    startup = [spec.get('python', 'python3'), '-I', '-B', '-c', (cat.ROOT/'bootstrap.py').read_text()]
    cmd += ['--', spec['host'], shlex.join(startup)]
    files = {name:base64.b64encode((cat.ROOT/name).read_bytes()).decode('ascii') for name in hashes}
    return cmd, wire.frame(dict(hashes=hashes, files=files, threads=THREADS,
                                workers=limit, existing=spec.get('existing')))


class Node:
    def __init__(self, name, spec, events, hashes):
        self.name = name
        self.spec = spec
        self.pending = {}
        self.events = events
        self.ready = None
        cmd, self.source = launch(spec, hashes)
        self.proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     env={**os.environ, 'PYTHONHASHSEED':'0',
                                          **{k:'1' for k in THREADS}})
        self.thread = Thread(target=self.read, daemon=True)
        self.thread.start()

    def read(self):
        try:
            if self.source:
                self.send(self.source)
            for line in self.proc.stdout:
                self.events.put((self, wire.parse(line)))
        except (EOFError, OSError) as exc:
            self.events.put((self, dict(disconnected=str(exc))))
            return
        except Exception as exc:
            self.events.put((self, dict(error=f'Invalid response: {exc}')))
            return
        self.events.put((self, dict(disconnected='end of worker stream')))

    def send(self, data):
        self.proc.stdin.write(data)
        self.proc.stdin.flush()

    def close(self):
        try:
            self.proc.stdin.close()
        except OSError:
            pass
        try:
            self.proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                self.proc.kill()
                self.proc.wait()
        self.thread.join(timeout=2)
        self.proc.stdout.close()


class Cluster:
    def __init__(self, specs, require_all, session):
        self.specs = specs
        self.strict = require_all
        self.session = session
        self.nodes = []
        self.events = Queue()
        self.hashes = cat.sources()
        self.requeued = Counter()

    def __enter__(self):
        try:
            for name, spec in self.specs.items():
                self.nodes.append(Node(name, spec, self.events, self.hashes))
            waiting = set(self.nodes)
            deadline = time.monotonic()+600
            while waiting:
                try:
                    node, hello = self.events.get(timeout=max(0, deadline-time.monotonic()))
                except Empty:
                    for node in list(waiting):
                        self.lost(node, 'startup timed out')
                    break
                waiting.discard(node)
                if 'disconnected' in hello:
                    self.lost(node, hello['disconnected'])
                    continue
                if (not hello.get('ready') or hello.get('files') != self.hashes
                        or hello.get('version') != cat.VERSION or hello['workers'] < 1):
                    raise ValueError(f'{node.name}: source or runtime handshake failed')
                node.ready = hello
                print(f"{node.name}: {hello['workers']} workers, {hello['runtime']['arch']}, "
                      f"Python {hello['runtime']['python']}", flush=True)
            return self
        except BaseException:
            self.__exit__()
            raise

    def __exit__(self, *unused):
        for node in self.nodes:
            node.close()
        self.nodes.clear()

    def lost(self, node, message):
        count = sum(len(t[-1]) for t in node.pending.values())
        self.requeued[node.name] += count
        print(f'{node.name}: {message}. Uncommitted maps: {count}.', file=sys.stderr, flush=True)
        self.nodes.remove(node)
        node.close()
        if self.strict or not self.nodes or node.name == 'local':
            raise RuntimeError(f'Lost required host {node.name}. Use --resume after recovery.')

    def manifest(self):
        return {node.name:dict(spec=node.spec, workers=node.ready['workers'],
                               runtime=node.ready['runtime']) for node in self.nodes}

    def dispatch(self, tasks):
        iterator = iter(tasks)
        retry = deque()
        exhausted = False
        counts = Counter()
        progress = {}

        def disconnect(node, message):
            retry.extend(node.pending.values())
            self.lost(node, message)
            node.pending.clear()

        while True:
            # Round robin on the initial fill. Thereafter the first free slot wins.
            while True:
                sent = False
                for node in list(self.nodes):
                    if len(node.pending) >= 2*node.ready['workers']:
                        continue
                    if retry:
                        task = retry.popleft()
                    elif not exhausted:
                        task = next(iterator, None)
                        if task is None:
                            exhausted = True
                            break
                    else:
                        break
                    key, payload = wire.request(task)
                    if not node.pending:
                        progress[node] = time.monotonic()
                    node.pending[key] = task
                    try:
                        node.send(payload)
                    except OSError as exc:
                        disconnect(node, str(exc))
                    sent = True
                if not sent:
                    break
            if not any(node.pending for node in self.nodes):
                if not exhausted or retry:
                    continue
                break
            try:
                node, answer = self.events.get(timeout=60)
            except Empty:
                # A live SSH session does not prove its worker pool is making progress.
                # No missing response can be treated as an exclusion.
                for stale in list(self.nodes):
                    if stale.pending and time.monotonic()-progress[stale] > 3600:
                        disconnect(stale, 'no batch returned in one hour')
                continue
            if node not in self.nodes:
                continue
            if 'error' in answer:
                raise RuntimeError(f"{node.name}: {answer['error']}")
            if 'disconnected' in answer:
                disconnect(node, answer['disconnected'])
                continue
            progress[node] = time.monotonic()
            task = node.pending.pop(answer['key'])
            result = wire.validate(task, answer)
            counts[node.name] += len(result[2])
            yield (*result, self.session + '/' + node.name)
        print('Maps by host for this scan:', dict(counts), flush=True)
