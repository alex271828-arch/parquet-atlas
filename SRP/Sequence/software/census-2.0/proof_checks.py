"""Consistency checks on proof outputs within a single Census 2.0 campaign."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sqlite3

from maps import canonical_faces


def bound(path, fingerprint):
    content = path.read_bytes()
    if sha256(content).hexdigest() != fingerprint:
        raise ValueError(f'Evidence digest mismatch at {path}')
    return json.loads(content)


def check_cover(folder, n, binding, source):
    path = folder / 'proof' / f'n{n}' / 'result.json'
    if str(path.relative_to(folder)) != binding['proof_report']:
        raise ValueError('Proof reported from a different pass')
    proof = bound(path, binding['proof_report_sha256'])
    if (proof['plan']['n'] != n or proof['source_sha256'] != source
            or proof['status'] != 'exhausted-provisional'
            or proof['count'] != len(proof['bodies'])
            or set(proof['plan']['intervals']) != set(proof['coverage'])
            or not proof['coverage'] or any(row.get('open') for row in proof['finite'].values())):
        raise ValueError(f'Incomplete proof at mark {n}')
    # Trace the binary subdivision tree from the exact initial partition.
    # An interval recorded as possible must be split or explicitly re-marked.
    db = sqlite3.connect(path.with_name('coverage.sqlite').as_uri() + '?mode=ro', uri=True)
    try:
        if db.execute('SELECT id,n FROM binding').fetchall() != [(source, n)]:
            raise ValueError('Interval database belongs to a different computation')
        rows = {(c, i, d): p for c, i, d, p in db.execute('SELECT c,i,d,possible FROM boxes')}
    finally:
        db.close()
    count = len(rows)
    residual = 0
    for case, stats in proof['coverage'].items():
        first = stats['first_depth']
        if first not in (8, 11):
            raise ValueError('Invalid initial subdivision')
        pending = [(i, first) for i in range(1 << first)]
        unresolved = set(map(tuple, stats['open']))
        if unresolved and (n != 7 or case.startswith('tri-') or proof['re_marking']['open']):
            raise ValueError(f'Unresolved intervals in {case}')
        leaves = maximum = 0
        mass = Fraction(0)
        while pending:
            i, d = pending.pop()
            verdict = rows.pop((case, i, d), None)
            if verdict == 0:
                leaves += 1
                maximum = max(maximum, d)
                mass += Fraction(1, 1 << d)
            elif verdict == 1:
                if (i, d) in unresolved:
                    unresolved.remove((i, d))
                    residual += 1
                else:
                    pending.extend(((2*i, d+1), (2*i+1, d+1)))
            else:
                raise ValueError(f'Invalid or missing interval {case}, {i}, {d}')
        if (unresolved or leaves != stats['leaves'] or maximum != stats['depth']
                or mass != Fraction(stats['mass'])):
            raise ValueError(f'Cover disagrees with the reported measures in {case}')
    if rows or (residual and proof['re_marking']['counts']['phase_boxes'] != residual):
        raise ValueError('Unaccounted dyadic intervals')
    if count != binding.get('dyadic_intervals_recorded', count):
        raise ValueError('Inconsistent number of dyadic intervals')
    return proof


def check_odd(folder, n, info):
    cfg = json.loads((folder/'marked-configuration.json').read_bytes())
    proof = check_cover(folder, n, info, cfg['proof_source_sha256'])
    published = [json.loads(line)['faces'] for line in (folder/'candidates.jsonl').read_bytes().splitlines()]
    if ([canonical_faces(item['faces']) for item in proof['bodies']] !=
            [tuple(map(tuple, faces)) for faces in published]):
        raise ValueError('The odd-pass constructions and export disagree')


def check_ambient(folder, info):
    if info['excluded_sizes'] != {'8': [7], '10': [7, 9]}:
        raise ValueError('Incorrect odd-face exclusions for even passes')
    menus = {}
    for n in (8, 10):
        row = info['domains'][str(n)]
        domain = bound(folder / f'link-domain-{n}.json', row['sha256'])
        menus[n] = set(map(tuple, domain['retained']))
        if domain['allowed_face_sizes'] != list(range(3, n+1)):
            raise ValueError('The auxiliary proof must use the entire ambient domain')
    if not menus[8] <= menus[10]:
        raise ValueError('The larger domain does not cover all vertex words of the smaller one')
    for n in (7, 9):
        regular = folder.parent / f'pass-{n:02d}'
        binding = info['inputs'][str(n)]
        primary = bound(regular/'proof'/f'n{n}'/'result.json', binding['proof_report_sha256'])
        if sha256((regular/'candidates.jsonl').read_bytes()).hexdigest() != binding['catalogue_sha256']:
            raise ValueError(f'Changed input to the auxiliary proof for mark {n}')
        enlarged = check_cover(folder, n, info['proofs'][str(n)], info['proof_source_sha256'])
        if (primary['bodies'] != enlarged['bodies'] or
                any(max(map(len, b['faces'])) != n for b in enlarged['bodies'])):
            raise ValueError(f'Unresolved mixed construction at mark {n}')
