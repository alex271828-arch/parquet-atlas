"""Content-addressed, data-only local norm checkpoints.

The caller holds the normal output lock and supplies its source/runtime/input
and seed identity. A blob is usable only through a reference committed in the
ordinary compiler checkpoint; directory discovery never adopts a blob.
"""
import hashlib
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace

SCHEMA = 'pde-integral-projection-payload-v1'
REFERENCE_SCHEMA = 'pde-integral-projection-reference-v1'


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')).encode()


def digest(value):
    return hashlib.sha256(encoded(value)).hexdigest()


def public(row):
    return {k: v for k, v in row.items() if not k.startswith('_')}


def ordinary(checkpoint):
    return {k: v for k, v in checkpoint.items() if k != 'local_projection'}


def encode_polynomial(p):
    return [[list(map(int, m)), str(c)] for m, c in p.terms()]


def decode_polynomial(rows, context, variable_count):
    from flint import fmpq
    terms = {}
    for m, c in rows:
        if len(m) != variable_count or any(type(e) is not int or e < 0 for e in m):
            raise ValueError('Invalid integral polynomial monomial')
        key = tuple(m)
        if key in terms:
            raise ValueError('Duplicate integral polynomial monomial')
        if not isinstance(c, str):
            raise ValueError('Integral polynomial coefficient is not a rational string')
        terms[key] = fmpq(c)
    return context.from_dict(terms)


def capture(I, value, row, initial_row):
    """The shared raw interface uses only sparse rational polynomial data."""
    names = ['h'+str(k) for k in reversed(range(I.count))] + ['_theta', 't']
    return dict(schema=SCHEMA, field_modulus=None if I.K.is_QQ else list(map(str, I.K.mod.to_list())),
                generator_count=I.count, variable_order=names, numerator_terms=encode_polynomial(value.p),
                denominator_exponents=list(value.exponent),
                denominator_factors=[encode_polynomial(p) for p in I.denpolys],
                exceptional_polynomials=[dict(kind=kind, index=index, terms=encode_polynomial(p)) for kind,index,p in I.poles],
                initial_row=public(initial_row), result_row=public(row),
                integral_arithmetic=dict(common_denominator_degree=I.D.numer.degree(),
                                         generator_scales=[s.numer.degree() for s in I.scales],
                                         retained_exceptional_factors=len(I.poles)),
                scope='Necessary norm numerator; denominator zeros and rational-circle infinity remain obligations.')


def restore(payload, T):
    """Decode for projection only; never reconstruct the integral tower."""
    from flint import fmpq_mpoly_ctx
    if payload.get('schema') != SCHEMA:
        raise ValueError('Unsupported integral projection payload')
    count = payload['generator_count']
    if type(count) is not int or count < 0 or count != len(T.relations):
        raise ValueError('Projection generator count differs from ordinary Tower')
    names = ['h'+str(k) for k in reversed(range(count))] + ['_theta', 't']
    if payload['variable_order'] != names:
        raise ValueError('Projection variable order changed')
    modulus = None if T.F.K.is_QQ else list(map(str, T.F.K.mod.to_list()))
    if payload['field_modulus'] != modulus:
        raise ValueError('Projection coefficient field changed')
    R = fmpq_mpoly_ctx.get(names, ordering='lex')
    def poly(rows):
        return decode_polynomial(rows, R, len(names))
    numerator = poly(payload['numerator_terms'])
    if any(numerator.degrees()[i] > 0 for i in range(count)):
        raise ValueError('Saved local norm retains a quadratic generator')
    factors = [poly(rows) for rows in payload['denominator_factors']]
    exponents = payload['denominator_exponents']
    if len(factors) != len(exponents) or any(type(n) is not int or n < 0 for n in exponents):
        raise ValueError('Invalid saved denominator exponents')
    if any(not factor for factor in factors):
        raise ValueError('Identically zero denominator cannot define a projection chart')
    poles = [(r['kind'], r['index'], poly(r['terms'])) for r in payload['exceptional_polynomials']]
    return SimpleNamespace(K=T.F.K, count=count, poles=poles), SimpleNamespace(p=numerator)


def project(payload, T, progress=lambda *args, **kwargs: None):
    from rational_projection import project as original_project, to_native
    I, value = restore(payload, T)
    polynomial, exceptional, metadata = original_project(I, value, progress)
    # Preserve the already projected scalar without the intermediate Tower cap.
    exported = to_native(polynomial, T.F)
    for kind, index, pole in exceptional:
        T.pole(to_native(pole, T.F))
    row = dict(payload['result_row'], projection_field='QQ', rational_projection=metadata,
               integral_arithmetic=payload['integral_arithmetic'])
    return exported, row


def fsync_directory(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


class ProjectionStore:
    def __init__(self, root, parent_binding):
        self.root = Path(root)
        if any(not parent_binding.get(k) for k in ('input_sha256', 'source', 'runtime', 'seed_identity')):
            raise ValueError('Normal input, source, runtime and exact seed identity are required')
        self.parent_binding = json.loads(encoded(parent_binding))

    def session(self, context):
        return Session(self, dict(context, parent_binding=self.parent_binding))


class Session:
    def __init__(self, store, context):
        self.store, self.context = store, json.loads(encoded(context))
        self.context_sha256 = digest(self.context)

    def commit(self, payload, checkpoint, on_checkpoint):
        cp = ordinary(checkpoint)
        binding = dict(context_sha256=self.context_sha256, ordinary_checkpoint_sha256=digest(cp),
                       stage=cp['stage'], row_sha256=digest(payload['initial_row']))
        blob = dict(payload=payload, binding=binding, context=self.context)
        raw = encoded(blob)
        key = hashlib.sha256(raw).hexdigest()
        root = self.store.root
        root.mkdir(parents=True, exist_ok=True)
        destination = root / (key+'.json')
        fd, name = tempfile.mkstemp(prefix='.projection-', dir=root)
        try:
            with os.fdopen(fd, 'wb') as stream:
                stream.write(raw)
                stream.flush()
                os.fsync(stream.fileno())
            if destination.exists():
                if hashlib.sha256(destination.read_bytes()).hexdigest() != key:
                    raise ValueError('Existing content-addressed projection blob changed')
                os.unlink(name)
            else:
                os.replace(name, destination)
            fsync_directory(root)
        finally:
            if os.path.exists(name):
                os.unlink(name)
        reference = dict(schema=REFERENCE_SCHEMA, payload_sha256=key, payload_bytes=len(raw), **binding)
        # Only this normal callback publishes the blob. Failure leaves an orphan.
        on_checkpoint(dict(cp, local_projection=reference))
        return reference

    def load(self, checkpoint):
        ref = checkpoint.get('local_projection')
        if ref is None:
            return None
        if ref.get('schema') != REFERENCE_SCHEMA:
            raise ValueError('Unsupported local projection reference')
        key = ref['payload_sha256']
        if not isinstance(key, str) or len(key) != 64 or any(c not in '0123456789abcdef' for c in key):
            raise ValueError('Invalid projection content address')
        if ref['context_sha256'] != self.context_sha256:
            raise ValueError('Saved projection belongs to another input/plan/seed/source/runtime')
        if ref['ordinary_checkpoint_sha256'] != digest(ordinary(checkpoint)) or ref['stage'] != checkpoint['stage']:
            raise ValueError('Saved projection belongs to another ordinary compiler checkpoint')
        raw = (self.store.root / (key+'.json')).read_bytes()
        if len(raw) != ref['payload_bytes'] or hashlib.sha256(raw).hexdigest() != key:
            raise ValueError('Saved projection blob bytes changed')
        blob = json.loads(raw)
        if blob['context'] != self.context or digest(blob['context']) != self.context_sha256:
            raise ValueError('Projection payload context changed')
        expected = {k: ref[k] for k in ('context_sha256', 'ordinary_checkpoint_sha256', 'stage', 'row_sha256')}
        if blob['binding'] != expected or digest(blob['payload']['initial_row']) != ref['row_sha256']:
            raise ValueError('Projection row binding changed')
        return blob['payload']
