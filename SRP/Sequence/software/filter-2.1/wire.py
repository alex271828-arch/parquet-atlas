"""Small typed messages on a persistent SSH pipe. Never unpickle network data."""
import base64
import hashlib
import json
import zlib

import engine


def frame(record):
    data = engine.encode(record).encode('ascii')
    return base64.b64encode(zlib.compress(data, 1)) + b'\n'


def parse(line):
    if not line.endswith(b'\n'):
        raise EOFError("truncated worker message")
    return json.loads(zlib.decompress(base64.b64decode(line[:-1], validate=True)))


def request(task):
    stage, n, options, first, offset, lines = task
    payload = frame([stage, n, options, first, offset, [x.decode('ascii') for x in lines]])
    return hashlib.sha256(payload).hexdigest(), payload


def compute(line):
    stage, n, options, first, offset, lines = parse(line)
    raw = [x.encode('ascii') for x in lines]
    _, end, rows = engine.process((stage, n, options, first, offset, raw))
    return frame(dict(key=hashlib.sha256(line).hexdigest(), end=end, rows=[
        [cid.hex(), flag, reason, base64.b64encode(blob).decode('ascii')]
        for _, _, cid, _, flag, reason, blob in rows
    ]))


def validate(task, response):
    """Reconstruct positions locally. Reject partial, reordered or misbound replies."""
    stage, n, _, first, pos, lines = task
    if not lines or len(response['rows']) != len(lines):
        raise ValueError("wrong response length")
    rows = []
    for i, (line, result) in enumerate(zip(lines, response['rows']), first):
        cid, flag, reason, encoded = result
        if json.loads(line)['candidate_id'] != cid or type(flag) is not int or flag not in (0, 1):
            raise ValueError(f"wrong candidate or verdict at {n}{stage} row {i}")
        blob = base64.b64decode(encoded, validate=True)
        proof = engine.unpack(blob)
        if (proof['excluded'] is not bool(flag)
                or proof.get('stage', proof['reason']) != reason):
            raise ValueError(f"wrong evidence at {n}{stage} row {i}")
        rows.append((stage, i, bytes.fromhex(cid), pos, flag, reason, blob))
        pos += len(line)
    if pos != response['end']:
        raise ValueError(f"wrong final offset at {n}{stage} row {first}")
    return first, pos, rows
