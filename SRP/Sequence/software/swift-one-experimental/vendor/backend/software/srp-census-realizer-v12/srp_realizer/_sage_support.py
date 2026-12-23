"""Bounded process and inert-DAG support copied from the island-v6 AA client.

This module performs no algebra and imports no solver or expression parser.
"""
import os
import signal
import subprocess
try:
    import resource
except ImportError:
    resource = None

from .arithmetic import Undecided

def _process_group_rss(group):
    info = subprocess.run(['ps','-axo','pgid=,rss='],stdin=subprocess.DEVNULL,
        capture_output=True,text=True,timeout=1)
    if info.returncode:
        raise Undecided('Sage AA memory monitor unavailable')
    total = 0
    for line in info.stdout.splitlines():
        values = line.split()
        if len(values)==2 and int(values[0])==group:
            total += int(values[1])*1024
    return total


def _kill_owned(process, owns_group):
    if owns_group:
        try:
            # Kill descendants even if the group leader exited first. This
            # session belongs to us, never to an optional worker or caller.
            os.killpg(process.pid,signal.SIGKILL)
        except ProcessLookupError:
            pass
    elif process.poll() is None:
        # A nested call shares its optional worker's group. Killing that group
        # here would kill our own Python caller. The outer worker owns cleanup
        # of that entire group, including when it interrupts us mid-call.
        process.kill()
    process.wait()


def _bounded_rlimit(kind, soft, hard):
    """Respect stricter inherited worker limits instead of trying to raise them."""
    old_soft, old_hard = resource.getrlimit(kind)
    if old_hard != resource.RLIM_INFINITY:
        hard = min(hard,old_hard)
    if old_soft != resource.RLIM_INFINITY:
        soft = min(soft,old_soft)
    resource.setrlimit(kind,(min(soft,hard),hard))


def validate_lazy_dag(encoded, max_nodes=200000, max_degree=512, max_bits=16384,
                      max_depth=100000, max_references=1000000):
    """Bounded shape validation only; no algebra, printing, or expression parser.

    Root indices define their embeddings independently of an interval supplied
    by a worker. Decode does not trust an approximate interval or evaluate a
    polynomial. Invalid real-root indices/domain operations fail at evaluation.
    """
    if not isinstance(encoded, dict) or encoded.get('format') != 'lazy-real-dag-v1':
        raise ValueError('Invalid lazy scalar encoding')
    nodes, points = encoded.get('nodes'), encoded.get('points')
    if not isinstance(nodes, list) or len(nodes) > max_nodes or not isinstance(points, dict):
        raise ValueError('Lazy scalar encoding exceeds node limit')
    depths, references = [], 0
    def integer(x):
        return type(x) is int and x.bit_length() <= max_bits
    for index, node in enumerate(nodes):
        if not isinstance(node, (list, tuple)) or not node or type(node[0]) is not str:
            raise ValueError('Invalid lazy scalar node')
        tag, children = node[0], ()
        if tag == 'Q':
            if len(node) != 3 or not integer(node[1]) or not integer(node[2]) or node[2] <= 0:
                raise ValueError('Invalid rational node')
        elif tag in ('Add', 'Mul'):
            if len(node) != 2 or not isinstance(node[1], (list, tuple)) or len(node[1]) < 2:
                raise ValueError('Invalid arithmetic node')
            children = node[1]
        elif tag == 'PowInteger':
            if len(node) != 3 or not integer(node[2]) or abs(node[2]) > 1048576:
                raise ValueError('Invalid integer power node')
            children = (node[1],)
        elif tag == 'Sqrt':
            if len(node) != 2:
                raise ValueError('Invalid square root node')
            children = (node[1],)
        elif tag == 'Root':
            if (len(node) != 3 or not isinstance(node[1], (list, tuple)) or
                    not 2 <= len(node[1]) <= max_degree+1 or
                    not all(integer(x) for x in node[1]) or node[1][0] <= 0 or
                    type(node[2]) is not int or not 0 <= node[2] < len(node[1])-1):
                raise ValueError('Invalid selected root descriptor')
            references += len(node[1])
        else:
            raise ValueError('Unknown lazy scalar node')
        references += len(children)
        if references > max_references or any(type(x) is not int or not 0 <= x < index for x in children):
            raise ValueError('Invalid or excessive DAG references')
        depth = 1 + max((depths[x] for x in children), default=0)
        if depth > max_depth:
            raise ValueError('Lazy scalar DAG exceeds depth allowance')
        depths.append(depth)
    for key, xyz in points.items():
        if not isinstance(key, str) or len(key) > 128 or not isinstance(xyz, (list, tuple)) or len(xyz) != 3:
            raise ValueError('Invalid point row')
        try:
            int(key)
        except ValueError as error:
            raise ValueError('Invalid vertex key') from error
        if any(type(x) is not int or not 0 <= x < len(nodes) for x in xyz):
            raise ValueError('Invalid point reference')
    if len(points) > max_nodes or len({int(x) for x in points}) != len(points):
        raise ValueError('Invalid point keys')
    return encoded

