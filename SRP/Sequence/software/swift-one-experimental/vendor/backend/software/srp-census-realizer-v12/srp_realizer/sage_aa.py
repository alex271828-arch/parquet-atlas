"""Optional, bounded exact signs using Sage's shared algebraic-real backend.

Only inert DAG nodes cross this boundary. Each context owns one persistent
worker, so common subexpressions and exact field relations survive successive
predicates. An unavailable executable permits the existing exact backend;
timeouts, invalid replies and failed algebra raise Undecided, never a sign.
"""
import atexit
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import selectors
import shutil
import subprocess
import time
import uuid
import weakref

from .arithmetic import Undecided

PROTOCOL = 'srp-sage-aa-v1'
DEFAULT_SECONDS = 300.0
MAX_BYTES = 16 * 1024**2
MAX_REPLY_BYTES = 4 * 1024**2
MAX_NODES = 200000
SAGE_APPLICATION = '/Applications/SageMath-10-0.app/Contents/Frameworks/Sage.framework/Versions/10.0/local/var/lib/sage/venv-python3.11.1/bin/sage'
_CLIENTS = weakref.WeakSet()


@lru_cache(maxsize=1)
def find_sage_command():
    """Discover an installed optional dependency; never install or download it."""
    for path in (shutil.which('sage'), SAGE_APPLICATION):
        if path and Path(path).is_file() and os.access(path, os.X_OK):
            return (str(Path(path).resolve()), '-python')
    return None


def _deadline(deadline):
    if time.monotonic() >= deadline:
        raise Undecided('Sage AA exact-sign time allowance exhausted')


class SageAAClient:
    """Owned process and protocol state; deliberately holds no scalar context."""
    def __init__(self, command=None, *, max_rss_bytes=2*1024**3):
        self.command = tuple(command) if command is not None else find_sage_command()
        self.max_rss_bytes = max_rss_bytes
        self.owner_pid = os.getpid()
        self.process = None
        self.owns_group = False
        self.sent_count = 0
        self.request = 0
        self.context_token = uuid.uuid4().hex
        self.arithmetic_uid = None
        self.statistics = dict(calls=0, transferred_nodes=0, evaluated_nodes=0,
                               worker_starts=0, last_seconds=0.0)
        _CLIENTS.add(self)

    def _detach_after_fork(self):
        if self.owner_pid == os.getpid():
            return
        # These descriptors are copies in the child. Never signal or wait for
        # the original parent's Sage process, or share its reply stream.
        if self.process is not None:
            for stream in (self.process.stdin, self.process.stdout):
                if stream is not None:
                    stream.close()
            # Only this fork-local Popen wrapper is being discarded. Prevent
            # its destructor from registering a non-child PID for later waits;
            # the actual parent's wrapper/process state is untouched.
            self.process.returncode = 0
        self.process = None
        self.owner_pid = os.getpid()
        self.sent_count = self.request = 0
        self.context_token = uuid.uuid4().hex

    def close(self):
        if self.owner_pid != os.getpid():
            self._detach_after_fork()
            return
        process, self.process = self.process, None
        self.sent_count = self.request = 0
        if process is not None:
            from ._sage_support import _kill_owned
            try:
                _kill_owned(process, self.owns_group)
            finally:
                for stream in (process.stdin, process.stdout):
                    if stream is not None:
                        stream.close()

    def __del__(self):
        try:
            self.close()
        except BaseException:
            pass  # Explicit close / process-owner atexit is authoritative.

    def _start(self, deadline):
        from . import optional_work
        from ._sage_support import _bounded_rlimit, resource
        _deadline(deadline)
        self.owns_group = not optional_work._WORKER and not os.environ.get('SRP_REGIONAL_JOB')
        def limits():
            if resource is not None and os.name == 'posix':
                _bounded_rlimit(resource.RLIMIT_FSIZE, MAX_BYTES, MAX_BYTES)
                if os.sys.platform != 'darwin':
                    _bounded_rlimit(resource.RLIMIT_AS, self.max_rss_bytes, self.max_rss_bytes)
        worker = Path(__file__).with_name('_sage_aa_worker.py')
        self.process = subprocess.Popen([*self.command, str(worker)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            start_new_session=self.owns_group, preexec_fn=limits, bufsize=0)
        os.set_blocking(self.process.stdin.fileno(), False)
        os.set_blocking(self.process.stdout.fileno(), False)
        self.sent_count = self.request = 0
        self.context_token = uuid.uuid4().hex
        self.statistics['worker_starts'] += 1
        _deadline(deadline)

    def sign(self, arithmetic, node_id, *, max_seconds=DEFAULT_SECONDS):
        return self._query(arithmetic, node_id, 'sign', max_seconds=max_seconds)

    def export(self, arithmetic, node_id, *, max_seconds=DEFAULT_SECONDS):
        """Return Q or selected rational-polynomial Root data, never an expression."""
        return self._query(arithmetic, node_id, 'export', max_seconds=max_seconds)

    def _query(self, arithmetic, node_id, operation, *, max_seconds):
        self._detach_after_fork()
        if self.command is None or os.name != 'posix':
            return None
        from . import optional_work
        from ._sage_support import _process_group_rss
        from ._sage_support import validate_lazy_dag
        seconds = float(max_seconds)
        if not math.isfinite(seconds) or seconds <= 0:
            raise Undecided('No Sage AA exact-sign allowance remains')
        seconds = min(DEFAULT_SECONDS, seconds)
        if optional_work._WORKER:
            seconds = min(seconds, optional_work.remaining_seconds())
        started = time.monotonic(); deadline = started + seconds
        if type(node_id) is not int or not 0 <= node_id < len(arithmetic._nodes):
            raise ValueError('Invalid exact scalar node')
        count = node_id+1
        if count > MAX_NODES:
            raise Undecided('Sage AA scalar DAG allowance exhausted')
        try:
            if self.arithmetic_uid != arithmetic._uid:
                self.close()
                self.arithmetic_uid = arithmetic._uid
            # Restart a worker that exited between requests; no old AA values
            # are presumed to survive. Every response is bound to a new nonce.
            if self.process is None or self.process.poll() is not None:
                self.close(); self._start(deadline)
            count = max(count, self.sent_count)
            encoded = dict(format='lazy-real-dag-v1', nodes=arithmetic._nodes[:count],
                           points={'0': [node_id,node_id,node_id]})
            validate_lazy_dag(encoded, max_nodes=MAX_NODES)
            _deadline(deadline)
            token = uuid.uuid4().hex; self.request += 1
            message = dict(protocol=PROTOCOL, token=token, request=self.request,
                           context=self.context_token, offset=self.sent_count,
                           nodes=encoded['nodes'][self.sent_count:], root=node_id,
                           operation=operation)
            payload = _encode_bounded(message, deadline)
            _deadline(deadline)
            result = self._exchange(payload, deadline, _process_group_rss)
            _deadline(deadline)
            try:
                reply = json.loads(result)
            except (ValueError, UnicodeError) as error:
                raise Undecided('Invalid Sage AA exact-sign response') from error
            if (not isinstance(reply, dict) or reply.get('protocol') != PROTOCOL or
                    reply.get('token') != token or reply.get('context') != self.context_token or
                    type(reply.get('request')) is not int or reply['request'] != self.request or
                    type(reply.get('root')) is not int or reply['root'] != node_id or
                    reply.get('operation') != operation):
                raise Undecided('Unbound Sage AA exact-sign response')
            if reply.get('status') != 'ok':
                raise Undecided('Sage AA did not establish an exact sign')
            if (type(reply.get('node_count')) is not int or reply['node_count'] != count or
                    type(reply.get('evaluated_nodes')) is not int or
                    not 0 <= reply['evaluated_nodes'] <= count):
                raise Undecided('Invalid Sage AA exact-sign certificate shape')
            if operation == 'sign':
                if type(reply.get('sign')) is not int or reply['sign'] not in (-1,0,1):
                    raise Undecided('Invalid Sage AA sign')
                answer = reply['sign']
            else:
                descriptor = reply.get('value')
                if not isinstance(descriptor,list) or not descriptor or descriptor[0] not in ('Q','Root'):
                    raise Undecided('Invalid Sage AA exact scalar export')
                validate_lazy_dag(dict(format='lazy-real-dag-v1',nodes=[descriptor],points={'0':[0,0,0]}))
                answer = tuple(descriptor) if descriptor[0]=='Q' else ('Root',tuple(descriptor[1]),descriptor[2])
            _deadline(deadline)
            self.statistics['calls'] += 1
            self.statistics['transferred_nodes'] += count-self.sent_count
            self.statistics['evaluated_nodes'] = reply['evaluated_nodes']
            self.statistics['last_seconds'] = time.monotonic()-started
            self.sent_count = count
            return answer
        except BaseException as error:
            self.close()
            if isinstance(error, (KeyboardInterrupt, SystemExit, Undecided)):
                raise
            raise Undecided('Sage AA exact-sign transport failed: '+type(error).__name__) from error

    def _exchange(self, payload, deadline, rss):
        process = self.process; sent = 0; received = bytearray(); last_memory = 0.0
        monitored_group = process.pid if self.owns_group else os.getpgrp()
        with selectors.DefaultSelector() as selector:
            selector.register(process.stdin, selectors.EVENT_WRITE, 'write')
            selector.register(process.stdout, selectors.EVENT_READ, 'read')
            while True:
                _deadline(deadline)
                if process.poll() is not None:
                    raise Undecided('Sage AA worker exited without an exact sign')
                now = time.monotonic()
                if now-last_memory >= .5:
                    if rss(monitored_group) > self.max_rss_bytes:
                        raise Undecided('Sage AA exact-sign memory allowance exhausted')
                    last_memory = now
                for key, mask in selector.select(min(.05, max(0,deadline-time.monotonic()))):
                    if key.data == 'write':
                        try:
                            sent += os.write(key.fd, payload[sent:sent+65536])
                        except BlockingIOError:
                            continue
                        if sent == len(payload):
                            selector.unregister(process.stdin)
                    else:
                        try:
                            chunk = os.read(key.fd, min(65536,MAX_REPLY_BYTES+1-len(received)))
                        except BlockingIOError:
                            continue
                        if not chunk:
                            raise Undecided('Sage AA worker closed its response stream')
                        received.extend(chunk)
                        if len(received) > MAX_REPLY_BYTES:
                            raise Undecided('Sage AA exact-sign response allowance exhausted')
                        if b'\n' in received:
                            if not received.endswith(b'\n') or received.count(b'\n') != 1 or sent != len(payload):
                                raise Undecided('Invalid Sage AA response framing')
                            return bytes(received[:-1])


def exact_sign(arithmetic, node_id, *, max_seconds=DEFAULT_SECONDS):
    """Return an exact sign or None only when the optional dependency is absent."""
    client = getattr(arithmetic, '_sage_aa_client', None)
    if client is None:
        client = SageAAClient()
        arithmetic._sage_aa_client = client
    return client.sign(arithmetic, node_id, max_seconds=max_seconds)


def exact_export(arithmetic, node_id, *, max_seconds=DEFAULT_SECONDS):
    """Explicit exact coefficient boundary sharing the same bounded AA worker."""
    client = getattr(arithmetic, '_sage_aa_client', None)
    if client is None:
        client = SageAAClient()
        arithmetic._sage_aa_client = client
    return client.export(arithmetic,node_id,max_seconds=max_seconds)


def _encode_bounded(message, deadline):
    pieces=[];size=1
    for piece in json.JSONEncoder(separators=(',',':'),allow_nan=False).iterencode(message):
        _deadline(deadline)
        encoded=piece.encode('ascii');size+=len(encoded)
        if size>MAX_BYTES:
            raise Undecided('Sage AA scalar transfer allowance exhausted')
        pieces.append(encoded)
    return b''.join(pieces)+b'\n'


def close_all():
    for client in list(_CLIENTS):
        client.close()


atexit.register(close_all)


def _expression_children(expression):
    """Describe supported native nodes without algebraic simplification.

    Integer exponents are inert node data, not a separately evaluated child.
    None denotes unsupported input and never an unknown or numerical sign.
    """
    import sympy as S
    if expression.is_Rational:
        return ()
    if expression.is_Add or expression.is_Mul:
        return expression.args if len(expression.args) >= 2 else None
    if expression.is_Pow:
        if expression.exp.is_Integer:
            return ((expression.base,) if abs(int(expression.exp)) <= 1048576
                    else None)
        if expression.exp == S.Rational(1, 2):
            return (expression.base,)
    return None


def _expression_size(expression):
    """Count unique supported nodes, bounded before allocating worker state."""
    pending, seen = [expression], set()
    while pending:
        value = pending.pop()
        if value in seen:
            continue
        children = _expression_children(value)
        if children is None:
            return None
        seen.add(value)
        if len(seen) > MAX_NODES:
            raise Undecided('Sage AA native expression node allowance exhausted')
        pending.extend(children)
    return len(seen)


class _ExpressionContext:
    """Per-owner native expression interning for the existing inert protocol."""
    def __init__(self):
        self._uid = uuid.uuid4().hex
        self._nodes = []
        self._expressions = {}

    def intern(self, expression):
        import sympy as S
        pending = [(expression, False)]
        while pending:
            value, ready = pending.pop()
            if value in self._expressions:
                continue
            children = _expression_children(value)
            if children is None:
                raise ValueError('Unsupported native expression node')
            if not ready:
                pending.append((value, True))
                pending.extend((child, False) for child in reversed(children)
                               if child not in self._expressions)
                continue
            if value.is_Rational:
                node = ('Q', int(value.p), int(value.q))
            elif value.is_Add or value.is_Mul:
                node = ('Add' if value.is_Add else 'Mul',
                        tuple(self._expressions[child] for child in children))
            elif value.exp.is_Integer:
                node = ('PowInteger', self._expressions[value.base], int(value.exp))
            elif value.exp == S.Rational(1, 2):
                node = ('Sqrt', self._expressions[value.base])
            else:
                raise ValueError('Unsupported native expression power')
            if len(self._nodes) >= MAX_NODES:
                raise Undecided('Sage AA accumulated expression node allowance exhausted')
            self._expressions[value] = len(self._nodes)
            self._nodes.append(node)
        return self._expressions[expression]


def sign_expression(expression, owner_arithmetic):
    """Exact sign of a large native radical DAG, or None when inapplicable.

    Small expressions retain the ordinary arithmetic fast path. A persistent
    context is attached to the caller's arithmetic object, so shared radicals
    and their exact algebraic relations survive successive sign queries.
    No approximate coordinate or tolerance enters this boundary. Once a
    supported query is attempted, resource/protocol failures raise Undecided.
    """
    import sympy as S
    if os.name != 'posix' or find_sage_command() is None:
        return None
    expression = S.sympify(expression)
    size = _expression_size(expression)
    if size is None or size < 128:
        return None
    context = getattr(owner_arithmetic, '_sage_aa_expression_context', None)
    if context is None:
        context = _ExpressionContext()
        owner_arithmetic._sage_aa_expression_context = context
    root = context.intern(expression)
    return exact_sign(context, root, max_seconds=DEFAULT_SECONDS)
