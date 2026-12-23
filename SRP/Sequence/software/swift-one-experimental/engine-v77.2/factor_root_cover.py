"""Complete factor-first complex-ball covers, with durable factor checkpoints.

The caller supplies a source/runtime/input binding and durably writes each
on_checkpoint value before returning. Checkpoints are trusted producer data:
hashes and shape checks detect stale or damaged data, not hostile forgery.
Restoration does not repeat factorization, isolation, or certificate replay.
"""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import re
from time import monotonic

from flint import arb, ctx, fmpz_poly

SCHEMA = 'pde-factor-root-cover-v1'
SOURCE_SHA256 = sha256(Path(__file__).read_bytes()).hexdigest()


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def _integer_coefficients(values):
    result = []
    for value in values:
        if type(value) is int:
            result.append(str(value))
        elif type(value) is str and re.fullmatch(r'[+-]?[0-9]+', value):
            result.append(str(int(value)))
        else:
            raise ValueError('Factor cover requires exact integer coefficients')
    while result and result[-1] == '0':
        result.pop()
    return result


def _factor(polynomial):
    return polynomial.factor()


def _balls(polynomial):
    return polynomial.complex_roots()


def _seal(state):
    state['sha256'] = digest({k: v for k, v in state.items() if k != 'sha256'})


def _validate(state, expected):
    """Cheap bound-data accounting; no polynomial product or roots replay."""
    if not isinstance(state, dict) or state.get('binding') != expected:
        raise ValueError('Changed factor-cover source/runtime/input/precision binding')
    if state.get('schema') != SCHEMA or state.get('sha256') != digest(
            {k: v for k, v in state.items() if k != 'sha256'}):
        raise ValueError('Damaged factor-cover checkpoint')
    factors = state['factors']
    if not isinstance(factors, list) or not isinstance(state.get('content'), str):
        raise ValueError('Malformed factorization checkpoint')
    if int(state['content']) == 0:
        raise ValueError('Zero factorization content')
    total = 0; seen = set(); pending = False
    for factor in factors:
        coefficients = factor['coefficients']
        degree = factor['degree']; multiplicity = factor['multiplicity']
        identity = digest(coefficients)
        if (not isinstance(coefficients, list) or coefficients != _integer_coefficients(coefficients)
                or type(degree) is not int or degree < 1 or degree != len(coefficients) - 1
                or type(multiplicity) is not int or multiplicity < 1
                or factor['factor_id'] != identity or identity in seen):
            raise ValueError('Malformed or duplicate factor identity')
        seen.add(identity); total += degree * multiplicity
        if 'isolation' not in factor:
            pending = True
            continue
        isolation = factor['isolation']
        if not isinstance(isolation, dict):
            raise ValueError('Malformed factor-isolation checkpoint')
        if pending:
            raise ValueError('Non-prefix factor-isolation checkpoint')
        if isolation.get('complex_root_count') != degree:
            raise ValueError('Incomplete factor complex-root coverage')
        balls = isolation['balls']
        if not isinstance(balls, list) or sum(b['multiplicity'] for b in balls) != degree:
            raise ValueError('Incomplete factor-ball multiplicities')
        for index, ball in enumerate(balls):
            if (ball['index'] != index or type(ball['index']) is not int
                    or type(ball['multiplicity']) is not int or ball['multiplicity'] < 1):
                raise ValueError('Missing or duplicate factor-ball identity')
            real, imag = arb(ball['real']), arb(ball['imag'])
            if not real.is_finite() or not imag.is_finite():
                raise ValueError('Nonfinite factor root ball')
            if ball['real_possible'] is not bool(imag.contains(0)):
                raise ValueError('Inconsistent real-root candidate filter')
    if total != expected['degree']:
        raise ValueError('Factorization degree mismatch')
    if state.get('complete') is not (not pending):
        raise ValueError('Inconsistent factor-cover completion')


def isolate(data, deadline, *, binding, checkpoint=None, on_checkpoint=None, progress=None):
    """Return a complete cover, or raise with all finished factors committed.

    C-level factorization and one factor's isolation are atomic work units;
    an external watchdog remains necessary to bound their wall time. Every
    finished unit is committed before consulting the deadline again.
    """
    coefficients = _integer_coefficients(data['polynomial'])
    if not coefficients:
        raise ValueError('Zero polynomial gives no finite parameter cover')
    degree = len(coefficients) - 1
    if data.get('degree') != degree or data.get('infinity_required') is not True:
        raise ValueError('Inconsistent finite-cover degree or infinity obligation')
    expected = dict(caller_sha256=digest(binding), polynomial_sha256=digest(coefficients),
                    degree=degree, precision_bits=ctx.prec, helper_sha256=SOURCE_SHA256)

    def time_left():
        if monotonic() >= deadline:
            raise TimeoutError('factor-root cover allowance exhausted')

    def commit():
        _seal(state)
        if on_checkpoint is not None:
            on_checkpoint(deepcopy(state))

    if checkpoint is None:
        time_left()
        if progress is not None:
            progress('factorization', degree)
        if degree:
            content, factors = _factor(fmpz_poly(list(map(int, coefficients))))
        else:
            content, factors = int(coefficients[0]), []
        records = []
        for factor, multiplicity in factors:
            values = list(map(str, factor))
            records.append(dict(coefficients=values, factor_id=digest(values),
                                degree=factor.degree(), multiplicity=int(multiplicity)))
        records.sort(key=lambda f: (f['degree'], tuple(map(int, f['coefficients']))))
        state = dict(schema=SCHEMA, binding=expected, content=str(content),
                     factors=records, complete=not records)
        _seal(state); _validate(state, expected); commit()
    else:
        state = deepcopy(checkpoint)
        _validate(state, expected)
    for index, factor in enumerate(state['factors']):
        if 'isolation' in factor:
            continue
        time_left()
        if progress is not None:
            progress('factor_isolation', index, factor['degree'])
        values = _balls(fmpz_poly(list(map(int, factor['coefficients']))))
        # Decimal serialization may widen a ball. Filter the retained outward
        # enclosure so a newly ambiguous near-real ball is kept conservatively.
        balls = [dict(index=i, real=str(z.real), imag=str(z.imag),
                      multiplicity=int(m), real_possible=bool(arb(str(z.imag)).contains(0)))
                 for i, (z, m) in enumerate(values)]
        if sum(b['multiplicity'] for b in balls) != factor['degree']:
            raise ArithmeticError('Incomplete factor complex-root isolation')
        factor['isolation'] = dict(complex_root_count=factor['degree'], balls=balls)
        state['complete'] = all('isolation' in f for f in state['factors'])
        commit()
    _validate(state, expected)
    rows = []; factors = []
    for factor in state['factors']:
        zero = factor['degree'] == 1 and factor['coefficients'][0] == '0'
        potential = []
        for ball in factor['isolation']['balls']:
            if not ball['real_possible']:
                continue
            row = dict(t=ball['real'], multiplicity=factor['multiplicity'] * ball['multiplicity'],
                       factor_id=factor['factor_id'], factor_ball_index=ball['index'])
            if zero:
                row.update(t='0', exact_rational='0')
            rows.append(row)
            potential.append(dict(interval=row['t'], factor_ball_index=ball['index'],
                                  multiplicity=ball['multiplicity']))
        factors.append(dict(coefficients=factor['coefficients'], factor_id=factor['factor_id'],
                            degree=factor['degree'], multiplicity=factor['multiplicity'],
                            complex_root_count=factor['isolation']['complex_root_count'],
                            potential_real=potential))
    rows.sort(key=lambda r: (float(arb(r['t']).mid()), r['factor_id'], r['factor_ball_index']))
    lookup = {(r['factor_id'], r['factor_ball_index']): i for i, r in enumerate(rows)}
    for factor in factors:
        for record in factor['potential_real']:
            record['rows'] = [lookup[factor['factor_id'], record['factor_ball_index']]]
    rows.append(dict(infinity=True))
    return dict(parameters=rows, degree=degree, complex_root_count=degree,
                precision_bits=ctx.prec, factor_records=factors,
                factor_isolation_sha256=state['sha256'])


def select_factors(cover, unresolved):
    """Reuse cached balls; each candidate is associated only to its origin row."""
    unresolved = set(unresolved)
    records = deepcopy(cover['factor_records'])
    for factor in records:
        factor['requires_exact'] = any(unresolved.intersection(r['rows']) for r in factor['potential_real'])
    return records


def matching_rows(cover, factor, real_ball):
    """All same-factor overlaps, with no cross-factor or disjointness shortcut."""
    return [i for i, row in enumerate(cover['parameters'])
            if row.get('factor_id') == factor['factor_id'] and real_ball.overlaps(arb(row['t']))]


def _artifact_path(directory, cover):
    seal = cover['factor_isolation_sha256']
    if type(seal) is not str or not re.fullmatch('[0-9a-f]{64}', seal):
        raise ValueError('Invalid factor-isolation artifact identity')
    relative = 'factor-isolation-covers/' + seal + '.json'
    return Path(directory) / relative, relative


def _artifact_payload(cover, checkpoint):
    """Bind already-validated producer data; no native arithmetic or replay."""
    if (not isinstance(checkpoint, dict) or checkpoint.get('schema') != SCHEMA
            or checkpoint.get('complete') is not True
            or checkpoint.get('sha256') != cover['factor_isolation_sha256']
            or checkpoint['sha256'] != digest({k: v for k, v in checkpoint.items() if k != 'sha256'})):
        raise ValueError('Missing or changed completed factor-isolation checkpoint')
    return dict(checkpoint=checkpoint, cover_sha256=digest(
        {k: v for k, v in cover.items() if k != 'factor_isolation_artifact'}))


def retain_artifact(directory, cover, checkpoint, save):
    """Write once before publishing the cover; existing evidence is immutable."""
    path, relative = _artifact_path(directory, cover)
    payload = _artifact_payload(cover, checkpoint)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if json.loads(path.read_bytes()) != payload:
            raise ValueError('Existing factor-isolation artifact differs')
    else:
        save(path, payload)
    result = dict(cover, factor_isolation_artifact=dict(path=relative,
                  sha256=sha256(path.read_bytes()).hexdigest()))
    verify_artifact(directory, result)
    return result


def verify_artifact(directory, cover):
    """Pure-data integrity/association check for pending or completed reuse."""
    path, relative = _artifact_path(directory, cover)
    reference = cover['factor_isolation_artifact']
    if not isinstance(reference, dict) or reference.get('path') != relative:
        raise ValueError('Changed factor-isolation artifact path')
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != reference.get('sha256'):
        raise ValueError('Changed factor-isolation artifact bytes')
    payload = json.loads(raw)
    if (not isinstance(payload, dict) or 'checkpoint' not in payload
            or payload != _artifact_payload(cover, payload['checkpoint'])):
        raise ValueError('Factor-isolation artifact does not bind this cover')
    return payload['checkpoint']
