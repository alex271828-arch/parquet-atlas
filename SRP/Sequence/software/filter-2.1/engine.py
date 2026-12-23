"""The only path from an input map to an exclusion. All decisions are geometric."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import hashlib
import importlib
import json
import multiprocessing as mp
import os
import signal
import zlib

MODULE = {'F':'standard', 'FE':'emptiness', 'FDE':'deeper'}
STAGES = tuple(MODULE)


def encode(value):
    return json.dumps(value, separators=(',', ':'), ensure_ascii=True, allow_nan=False)


def prewarm(stage):
    return importlib.import_module(MODULE[stage]).prewarm()


def init_worker():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def jobs(function, inputs, workers):
    """Bound resident work. Commit completed chunks without waiting for slow siblings."""
    if workers == 1:
        for job in inputs:
            yield function(job)
        return
    pool = ProcessPoolExecutor(workers, mp_context=mp.get_context('spawn'), initializer=init_worker)
    pending = set()
    it = iter(inputs)
    try:
        while True:
            while len(pending) < 3 * workers:
                job = next(it, None)
                if job is None:
                    break
                pending.add(pool.submit(function, job))
            if not pending:
                return
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for item in done:
                yield item.result()
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def read_row(line, n, stage):
    row = json.loads(line)
    faces = row['faces']
    if row['schema'] != 'srp-closed-candidate-v1' or not faces:
        raise ValueError('invalid Census record')
    expected = hashlib.sha256(repr((-1,tuple(map(tuple,faces)))).encode('ascii')).hexdigest()
    if row['candidate_id'] != expected:
        raise ValueError('candidate ID differs from the face list')
    if stage == 'F':
        counts = Counter(map(len, faces))
        if min(counts)<3 or max(counts)!=n or (n in (8,10) and counts.keys() & {7,9}):
            raise ValueError('faces outside pass alphabet')
        if any(f'{n}{s}' in row for s in STAGES):
            raise ValueError('input already has Filter labels')
        nv = row['vertex_count']
        if (not isinstance(nv,int) or nv < 4 or nv > sum(map(len,faces))
                or row['edge_count']*2 != sum(map(len,faces))
                or nv-row['edge_count']+len(faces)!=2
                or row['face_count']!=len(faces)
                or row['face_counts']!={str(k):v for k,v in counts.items()}
                or any(len(set(f))!=len(f) or any(type(v) is not int or not 0<=v<nv for v in f) for f in faces)
                or {v for f in faces for v in f} != set(range(nv))):
            raise ValueError('invalid Census vertex labels or counts')
    return row


def evaluate(stage, faces, options):
    """Preserve any inconclusive decision. Unexpected failures abort the batch."""
    module = importlib.import_module(MODULE[stage])
    try:
        result = module.evaluate(faces, **options)
    except ArithmeticError as exc:
        return dict(excluded=False,reason='arithmetic_inconclusive',exception=type(exc).__name__)
    if type(result.get('excluded')) is not bool or not isinstance(result.get('reason'),str):
        raise ValueError('invalid geometric verdict')
    if not result['excluded']:
        return dict(excluded=False,reason=result['reason'])
    if stage == 'F':
        name = result['stage']
        check = result['stages'][name]
        if check.get('excluded') is not True:
            raise ValueError('missing standard contradiction')
        return dict(excluded=True, reason=result['reason'], stage=name, check=check)
    if stage == 'FDE':
        if not result.get('certificate'):
            raise ValueError('missing FDE certificate')
        return dict(excluded=True, reason=result['reason'], certificate=result['certificate'])
    if not result.get('routes') or not result.get('input_sha256'):
        raise ValueError('missing FE evidence')
    return result


def pack(data):
    raw = encode(data).encode()
    return b'Z'+zlib.compress(raw,1) if len(raw)>384 else b'J'+raw


def unpack(blob):
    if blob[:1] not in (b'J',b'Z'):
        raise ValueError('invalid decision format')
    return json.loads(zlib.decompress(blob[1:]) if blob[:1]==b'Z' else blob[1:])


def process(task):
    stage, n, options, first, offset, lines = task
    decisions = []
    for number, line in enumerate(lines, first):
        try:
            row = read_row(line,n,stage)
            verdict = evaluate(stage,row['faces'],options)
            decisions.append((stage, number, bytes.fromhex(row['candidate_id']), offset,
                              int(verdict['excluded']), verdict.get('stage',verdict['reason']),pack(verdict)))
            offset += len(line)
        except Exception as exc:
            raise RuntimeError(f'{n}{stage} parent row {number}: {exc}') from exc
    return first, offset, decisions


def reproduce(stage, faces, saved):
    if saved.get('excluded') is not True:
        return False
    module = importlib.import_module(MODULE[stage])
    if stage == 'F':
        name = saved['stage']
        check=saved['check']
        if (check.get('excluded') is not True or
                (check.get('kind') or check.get('reason') or name)!=saved['reason']):
            return False
        # Recheck stored rational witnesses directly, even if a fresh
        # numerical proposal might have picked different coefficients.
        if name in ('linear','psd'):
            from standard_support import certificates
            verify=certificates.verify_linear if name=='linear' else certificates.verify_psd
            gap=verify(faces,check['certificate'])
            return gap is not None and gap==check['verification']
        if name=='rank':
            from standard_support.metric_filter import verify
            proof=check['certificate']
            if proof['kind']!=check['kind'] or proof['format']!='forced-distance-minor-1':
                return False
            return verify(faces,proof)
        if name=='propagation':
            from standard_support.propagation_filter import verify
            import numpy as np
            # Use the same BLAS warning policy as discovery. Explicit
            # finiteness and integer interval checks remain mandatory.
            with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
                return verify(faces,check['certificate'])
        if name=='gram':
            actual=module._gram_reference(faces)
            actual.pop('seconds',None)
            return actual==check
        actual=dict(module.STAGES)[name](faces)
        return (actual.get('excluded') is True and
                (actual.get('kind') or actual.get('reason') or name)==saved['reason'])
    return module.replay(faces,saved if stage=='FE' else saved['certificate'])


def replay_batch(task):
    stage,n,rows = task
    for line,candidate,proof in rows:
        row=read_row(line,n,stage)
        if candidate.hex()!=row['candidate_id'] or not reproduce(stage,row['faces'],unpack(proof)):
            raise ValueError(f'Unreproduced {stage} rejection for {candidate.hex()}')
    return len(rows)
