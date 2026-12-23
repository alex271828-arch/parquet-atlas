"""Pure same-ideal prefix join in the caller's existing exact coefficient field.

The coordinator validates the trusted positive native producer and every raw
artifact before calling. This helper performs no native call or field discovery.
"""
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from sympy.polys.rings import ring

SCHEMA = 'trusted-native-prefix-refinement-v2'
PAYLOAD_HASH = 'canonical-json-no-newline-v1'
PRESENTATION = 'native-parent-presentation-v1'
PRESENTATION_RULE = 'lex_coordinate_degree_terms_rows_previous_on_tie'
PREVIOUS = 'previous_reduced_generators'
BASIS = 'completed_native_basis'


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def _sha(value):
    if not isinstance(value, str) or len(value) != 64 or any(c not in '0123456789abcdef' for c in value):
        raise ValueError('Explicit SHA256 required')
    return value


def _artifact(reference, payload):
    if (not isinstance(reference, dict) or reference.get('payload_hash_convention') != PAYLOAD_HASH
        or reference.get('payload_sha256') != digest(payload) or '_native_stage' in payload):
        raise ValueError('Changed payload or ambiguous artifact hash convention')
    _sha(reference.get('artifact_bytes_sha256'))


def _rational(text, domain):
    if not isinstance(text, str):
        raise ValueError('Canonical rational coefficient string required')
    value = Fraction(text)
    if str(value) != text:
        raise ValueError('Noncanonical rational coefficient')
    return domain(value.numerator, value.denominator)


def _decode(terms, source_count, target, injection):
    """Import canonical native ANPs into the SAME K; no expression conversion."""
    K = target.domain; degree = 1 if K.is_QQ else K.mod.degree()
    if not isinstance(terms, list) or len(injection) != source_count:
        raise ValueError('Malformed sparse polynomial/injection')
    result = {}; previous = None
    for term in terms:
        if not isinstance(term, list) or len(term) != 2:
            raise ValueError('Malformed sparse term')
        monomial, coefficients = term
        if (not isinstance(monomial, list) or len(monomial) != source_count
            or any(type(e) is not int or e < 0 for e in monomial)):
            raise ValueError('Changed coordinate order')
        key = tuple(monomial)
        if previous is not None and key <= previous:
            raise ValueError('Sorted unique sparse monomials required')
        previous = key
        if not isinstance(coefficients, list) or not 1 <= len(coefficients) <= degree:
            raise ValueError('Malformed descending ANP')
        native = [_rational(c, K if K.is_QQ else K.dom) for c in coefficients]
        if not native[0]:
            raise ValueError('Leading zero sparse coefficient')
        value = native[0] if K.is_QQ else K.new(native)
        mapped = [0]*target.ngens
        for i, exponent in enumerate(monomial):
            mapped[injection[i]] = exponent
        result[tuple(mapped)] = value
    return target.from_dict(result)


def _substitute(polynomial, images, target):
    if polynomial.ring.ngens != len(images):
        raise ValueError('Substitution scalar order differs')
    powers = {}; answer = target.zero
    for monomial, coefficient in polynomial.items():
        term = target.ground_new(coefficient)
        for i, exponent in enumerate(monomial):
            if exponent:
                key = (i, exponent)
                if key not in powers:
                    powers[key] = images[i]**exponent
                term *= powers[key]
        answer += term
    return answer


def _padded(terms, extra):
    return [[list(m)+[0]*extra, deepcopy(c)] for m, c in terms]


def presentation_cost(rows):
    """Support-only statistic of already canonical exact-field polynomials."""
    if not isinstance(rows, list):
        raise ValueError('Canonical sparse parent rows required')
    degree, terms, nonzero = -1, 0, 0
    for row in rows:
        if not isinstance(row, list):
            raise ValueError('Canonical sparse parent row required')
        previous = None
        for term in row:
            if not isinstance(term, list) or len(term) != 2:
                raise ValueError('Malformed parent term')
            m, c = term
            if (not isinstance(m, list) or any(type(e) is not int or e < 0 for e in m)
                or not isinstance(c, list) or not c or c[0] == '0'
                or any(not isinstance(q, str) for q in c)):
                raise ValueError('Malformed canonical parent support')
            key = tuple(m)
            if previous is not None and key <= previous:
                raise ValueError('Sorted unique parent monomials required')
            previous = key
            degree = max(degree, sum(m))
        terms += len(row); nonzero += bool(row)
    return [degree, terms, nonzero]


def _presentation_choice(costs):
    if not isinstance(costs, dict) or set(costs) != {PREVIOUS, BASIS}:
        raise ValueError('Both exact parent presentation costs required')
    for value in costs.values():
        if (not isinstance(value, list) or len(value) != 3
            or any(type(x) is not int for x in value)
            or value[0] < -1 or not 0 <= value[2] <= value[1]
            or (value[0] == -1) != (value[1] == 0)
            or (value[1] == 0) != (value[2] == 0)):
            raise ValueError('Malformed parent presentation cost')
    return PREVIOUS if costs[PREVIOUS] <= costs[BASIS] else BASIS


def _presentation_source(selected, refs, binding):
    return deepcopy(refs['previous_reconstruction'] if selected == PREVIOUS else binding['basis'])


def check_presentation(presentation, previous, binding, refs, solve, appended_rows):
    """Cheap retained-source/support joins; no basis parse or ideal replay.

    An unselected native basis cost is producer metadata bound to the immutable
    basis. Its numerical quality is not an admissibility premise: both permitted
    presentations generate the same ideal under the checked producer contract.
    """
    if (not isinstance(presentation, dict)
        or set(presentation) != {'schema','rule','selected','costs','row_counts','selected_source'}
        or presentation['schema'] != PRESENTATION or presentation['rule'] != PRESENTATION_RULE):
        raise ValueError('Explicit parent presentation lineage required')
    selected = _presentation_choice(presentation['costs'])
    counts = presentation['row_counts']
    if (presentation['selected'] != selected or not isinstance(counts, dict)
        or set(counts) != {PREVIOUS, BASIS}
        or any(type(n) is not int or n < 0 for n in counts.values())
        or any(counts[k] < presentation['costs'][k][2] for k in counts)
        or counts[PREVIOUS] != len(previous['equations'])
        or presentation['costs'][PREVIOUS] != presentation_cost(previous['equations'])
        or presentation['selected_source'] != _presentation_source(selected, refs, binding)):
        raise ValueError('Changed parent presentation choice/source')
    count = counts[selected]; rows = solve['equations']
    origins = [dict(kind=selected, index=i) for i in range(count)]+[
        dict(kind='appended_original_row', index=i) for i in appended_rows]
    if (len(rows) != len(origins) or solve['generator_origins'] != origins
        or presentation_cost(rows[:count]) != presentation['costs'][selected]):
        raise ValueError('Changed selected parent rows or appended provenance')
    if selected == PREVIOUS:
        extra = len(solve['variables'])-len(previous['variables'])
        if extra < 0 or rows[:count] != [_padded(p, extra) for p in previous['equations']]:
            raise ValueError('Saved parent generators were reinterpreted')
    return True


def _native_join(binding, basis_text, previous_original, previous_reconstruction, refs):
    """Descriptor checks supplement, never replace, positive_basis's contract."""
    r = previous_reconstruction
    if (binding.get('schema') != 'normal-positive-native-basis-v1'
        or type(binding.get('dimension')) is not int or binding['dimension'] <= 0
        or binding.get('quotient_dimension') != -1):
        raise ValueError('Checked completed positive-dimensional native basis required')
    if (binding['basis']['sha256'] != sha256(basis_text.encode()).hexdigest()
        or binding['original']['sha256'] != refs['previous_original']['artifact_bytes_sha256']
        or binding['reconstruction']['sha256'] != refs['previous_reconstruction']['artifact_bytes_sha256']
        or binding['field'] != previous_original['field']
        or binding['selected_real_embedding'] != r['selected_real_embedding']
        or binding['native_variables'] != ['x'+str(i) for i in range(len(r['variables']))]
        or binding['parent_variables'] != r['native_variables']
        or binding['original_active_variables'] != r['variables']):
        raise ValueError('Changed native field/identifier/parent/basis association')


def join(previous_original, previous_reconstruction, appended_original, appended_system, *,
         append_metadata, basis_text, basis_binding, artifact_refs, source_sha256,
         codec, parse_basis, affine_reduce):
    """Return full original reconstruction and separate solve-ring provenance.

    All artifact byte hashes have already been checked by the caller. The native
    descriptor must be freshly obtained by positive_basis; arbitrary hashes do
    not establish the same-ideal premise. This function never reads a file.
    """
    _sha(source_sha256)
    originals = dict(previous_original=previous_original,
                     previous_reconstruction=previous_reconstruction, appended_original=appended_original)
    if set(artifact_refs) != set(originals):
        raise ValueError('Complete explicit parent/new artifact references required')
    for name, payload in originals.items():
        _artifact(artifact_refs[name], payload)
    old, previous, new = previous_original, previous_reconstruction, appended_original
    K, R = appended_system['field'], appended_system['ring']
    if (old.get('schema') != 'native-local-metric-coefficients-v1'
        or new.get('schema') != old['schema']
        or old.get('source_sha256') != source_sha256 or new.get('source_sha256') != source_sha256):
        raise ValueError('Changed coefficient producer/schema; no implicit legacy adoption')
    if not K.is_Field or not K.is_Exact or R.domain != K:
        raise ValueError('Existing exact coefficient field required')
    if (old.get('guards') != [] or new.get('guards') != [] or appended_system.get('guards') != []
        or old['field'] != new['field'] or previous['field'] != old['field']
        or codec.field_info(K) != new['field'] or old['field_basis'] != new['field_basis']
        or codec.coefficient_basis(K) != new['field_basis']):
        raise ValueError('Changed coefficient field/selected basis or unsupported guards')
    names, old_names = new['variables'], old['variables']; n, old_n = len(names), len(old_names)
    if (n < old_n or names[:old_n] != old_names or len(set(names)) != n
        or any(not isinstance(s, str) or not s.isidentifier() for s in names)
        or list(map(str, appended_system['variables'])) != names or R.ngens != n
        or previous['original_variables'] != old_names):
        raise ValueError('Changed append-only full coordinate order')
    active = previous['active_indices']
    if (not isinstance(active, list) or not active or active != sorted(set(active))
        or any(type(i) is not int or not 0 <= i < old_n for i in active)
        or previous['variables'] != [old_names[i] for i in active]
        or previous['native_variables'] != previous['variables']
        or len(previous['original_scalar_map']) != old_n):
        raise ValueError('Changed old reduced coordinate order/map')
    if previous['original_system_sha256'] != artifact_refs['previous_original']['artifact_bytes_sha256']:
        raise ValueError('Old reconstruction lost original file-byte association')
    embedding = previous['selected_real_embedding']
    if ((embedding is None) != K.is_QQ or (embedding is not None and
        (embedding.get('degree') != new['field']['degree'] or
         embedding.get('selected_expression') != new['field'].get('selected_generator') or
         embedding.get('variable') in names))):
        raise ValueError('Changed selected real coefficient embedding')
    if append_metadata.get('euclidean_scale') != previous['euclidean_scale']:
        raise ValueError('Changed physical reconstruction scale')
    extension = append_metadata['append']; old_rows = len(old['equations'])
    if extension.get('schema') != 'native-field-prefix-append-v1':
        raise ValueError('Checked append producer required')
    _sha(extension.get('parent_payload_sha256')); _sha(extension.get('parent_artifact_sha256'))
    new_indices = list(range(old_n, n)); appended_rows = list(range(old_rows, len(new['equations'])))
    if (extension['old_variable_count'] != old_n or extension['old_equation_count'] != old_rows
        or extension['old_to_new_indices'] != list(range(old_n))
        or extension['new_variable_indices'] != new_indices
        or extension['appended_equation_indices'] != appended_rows
        or extension['old_cut']['segment_index'] != append_metadata['local_cut']['segment_index']
        or extension['old_cut']['stage'] >= append_metadata['local_cut']['stage']
        or len(appended_system['equations']) != len(new['equations'])):
        raise ValueError('Changed append stage/equation/index association')
    for i, row in enumerate(old['equations']):
        transported = deepcopy(row); transported['terms'] = _padded(row['terms'], n-old_n)
        if new['equations'][i] != transported:
            raise ValueError('Old original row/provenance was not retained')
    new_points = dict(new['points'])
    if len(new_points) != len(new['points']) or set(new_points) != set(appended_system['points']):
        raise ValueError('Changed original point-label association')
    if (any(p.ring != R for p in appended_system['equations'])
        or any(len(point) != 3 or any(p.ring != R for p in point) for point in appended_system['points'].values())):
        raise ValueError('Live appended polynomial ring or point shape differs')
    for label, point in old['points']:
        if new_points.get(label) != [_padded(p, n-old_n) for p in point]:
            raise ValueError('An old point map was overwritten')
    _native_join(basis_binding, basis_text, old, previous, artifact_refs)

    injection = active+new_indices
    Q = ring(tuple(appended_system['variables'][i] for i in injection), K)[0]
    old_map = [_decode(p, len(active), Q, list(range(len(active)))) for p in previous['original_scalar_map']]
    if any(old_map[index] != Q.gens[j] for j, index in enumerate(active)):
        raise ValueError('Old active coordinates do not reconstruct themselves')
    full_map = old_map+list(Q.gens[len(active):])
    parse_names = list(previous['variables'])+([] if K.is_QQ else [embedding['variable']])
    native_names = list(basis_binding['native_variables'])+([] if K.is_QQ else ['theta'])
    formal = parse_basis(basis_text, parse_names, native_names=native_names)
    theta = None if K.is_QQ else K.new([K.dom.one, K.dom.zero])
    basis = []
    for row in formal:
        coefficients = {}
        for monomial, coefficient in row:
            if len(monomial) != len(parse_names):
                raise ValueError('Native parsed coordinate order changed')
            q = _rational(coefficient, K if K.is_QQ else K.dom)
            value = q if K.is_QQ else K.new([q])*theta**monomial[-1]
            key = tuple(monomial[:len(active)])+(0,)*len(new_indices)
            coefficients[key] = coefficients.get(key, K.zero)+value
        basis.append(Q.from_dict({m:c for m,c in coefficients.items() if c}))
    prior = [_decode(p, len(active), Q, list(range(len(active)))) for p in previous['equations']]
    costs = {PREVIOUS: presentation_cost([codec.sparse(K, p) for p in prior]),
             BASIS: presentation_cost([codec.sparse(K, p) for p in basis])}
    selected = _presentation_choice(costs)
    chosen = prior if selected == PREVIOUS else basis
    presentation = dict(schema=PRESENTATION, rule=PRESENTATION_RULE, selected=selected, costs=costs,
                        row_counts={PREVIOUS:len(prior), BASIS:len(basis)},
                        selected_source=_presentation_source(selected, artifact_refs, basis_binding))
    appended = [_substitute(appended_system['equations'][i], full_map, Q) for i in appended_rows]
    points = {v: tuple(_substitute(p, full_map, Q) for p in point)
              for v, point in appended_system['points'].items()}
    generators = chosen+appended
    reduced = affine_reduce(generators, Q, points)
    final_map = [_substitute(p, reduced['reconstruction'], Q) for p in full_map]
    live = reduced['active']; full_active = [injection[i] for i in live]
    solve_steps = [dict(variable_in_solve_ring=s['variable'], original_coordinate_index=injection[s['variable']],
                        coefficient=codec.coefficient(K, s['coefficient']),
                        replacement_in_solve_ring=codec.sparse(K, s['replacement']),
                        constraint_in_solve_ring=codec.sparse(K, s['constraint']), rowspace_rank=s['rowspace_rank'])
                   for s in reduced['steps']]
    lineage = dict(schema=SCHEMA, source_sha256=source_sha256,
                   artifact_refs=deepcopy(artifact_refs), positive_native_basis=deepcopy(basis_binding),
                   basis_text_sha256=sha256(basis_text.encode()).hexdigest(),
                   native_identifier_map=list(map(list, zip(native_names, parse_names))),
                   coefficient_basis=deepcopy(new['field_basis']), selected_real_embedding=deepcopy(embedding),
                   parent_presentation=presentation,
                   append_provenance=deepcopy(extension), old_original_rows=old_rows,
                   appended_original_row_indices=appended_rows, solve_variables=[names[i] for i in injection],
                   solve_to_original_indices=injection, solve_ring_steps=solve_steps,
                   same_ideal_premise='Saved exact reduced parent ideal and selected complete native basis generate the same ideal; positive eligibility checked by coordinator',
                   operation='Selected parent generators + H(r(z),u); constant-field affine reduction; full polynomial reconstruction')
    reconstruction = dict(field=deepcopy(new['field']), field_basis=deepcopy(new['field_basis']),
        original_variables=list(names), variables=[names[i] for i in full_active],
        native_variables=[names[i] for i in full_active], active_indices=full_active,
        equations=[codec.sparse(K, p, live) for p in reduced['equations']],
        original_scalar_map=[codec.sparse(K, p, live) for p in final_map],
        point_map=[[v,[codec.sparse(K, p, live) for p in point]] for v,point in sorted(reduced['points'].items())],
        elimination_steps=[], refinement_lineage=lineage, stats=codec.stats(reduced['equations']),
        inconsistent_by_constant_rows=reduced['inconsistent'], euclidean_scale=deepcopy(previous['euclidean_scale']),
        selected_real_embedding=deepcopy(embedding), original_system_sha256=artifact_refs['appended_original']['artifact_bytes_sha256'])
    solve_data = dict(schema='native-prefix-joined-generators-v2', variables=[names[i] for i in injection],
                      field=deepcopy(new['field']), field_basis=deepcopy(new['field_basis']),
                      equations=[codec.sparse(K, p) for p in generators],
                      generator_origins=[dict(kind=selected, index=i) for i in range(len(chosen))]+
                          [dict(kind='appended_original_row', index=i) for i in appended_rows],
                      lineage_sha256=digest(lineage), payload_hash_convention=PAYLOAD_HASH)
    check_presentation(presentation, previous, basis_binding, artifact_refs, solve_data, appended_rows)
    return dict(reconstruction=reconstruction, solve_data=solve_data,
                solve_system=dict(field=K, ring=Q, equations=generators, points=points, guards=[]), reduced=reduced)
