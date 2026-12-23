"""Exact coefficient-subfield reduction, independent of any geometry solver.

The caller supplies a genuine number-field minimal polynomial. Divide a
nonzero input P by one nonzero coefficient a, then close the Q-span of its
coefficients and 1 under multiplication. This finite subalgebra L of a field
is itself a field. N_K(P)=N_K(a)*N_L(P/a)^[K:L]. Thus either norm has the same
parameter zero set. Existing pole and infinity obligations are untouched.
"""
from time import monotonic
from operator import index
from flint import fmpq, fmpq_mat, fmpq_poly


def check_deadline(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise TimeoutError('Coefficient-subfield allowance')


def row(p, degree):
    return [p[i] for i in range(degree)]


def span(polynomials, degree):
    reduced, rank = fmpq_mat([row(p, degree) for p in polynomials]).rref()
    basis = [fmpq_poly([reduced[i, j] for j in range(degree)]) for i in range(rank)]
    pivots = [next(j for j in range(degree) if p[j]) for p in basis]
    return basis, pivots


def coordinates(p, basis, pivots):
    coeffs = [p[i] for i in pivots]
    if sum((b*c for b, c in zip(basis, coeffs)), fmpq_poly(0)) != p:
        raise ValueError('Coefficient is outside the verified subalgebra')
    return coeffs


def analyze(terms, generator_count, field_modulus, deadline=None, progress=lambda *a, **k: None, max_dimension=None):
    """Return exact normalized coefficients and a verified closed Q-basis."""
    began = monotonic()
    if field_modulus is None:
        modulus = fmpq_poly([0, 1])
    else:
        modulus = fmpq_poly(list(map(fmpq, reversed(field_modulus))))
        if modulus.degree() < 1: raise ValueError('Invalid field modulus')
        modulus = modulus / modulus.leading_coefficient()
    d = modulus.degree(); coeffs = {}
    for powers, c in terms:
        check_deadline(deadline)
        try: powers = tuple(index(i) for i in powers)
        except TypeError as exc: raise ValueError('Invalid monomial') from exc
        if len(powers) != generator_count+2 or any(powers[:generator_count]):
            raise ValueError('Uneliminated or mismatched generators')
        if any(i < 0 for i in powers): raise ValueError('Invalid monomial')
        if field_modulus is None and powers[-2]: raise ValueError('Unexpected field generator')
        exponent, j = powers[-2:]
        coeffs[j] = coeffs.get(j, fmpq_poly(0)) + fmpq_poly([0]*exponent+[fmpq(c)])
    coeffs = {j: p % modulus for j, p in coeffs.items() if p % modulus}
    if not coeffs:
        return dict(zero=True, field_degree=d, seconds=monotonic()-began)
    raw_basis, _ = span(list(coeffs.values()), d)
    selected, scalar = min(coeffs.items(), key=lambda item: sum(len(str(c)) for c in item[1].coeffs()))
    g, inverse, _ = scalar.xgcd(modulus)
    if not g.is_one(): raise ValueError('Nonzero coefficient is not invertible; modulus is not a field')
    normalized = {}
    for j, p in coeffs.items():
        check_deadline(deadline); normalized[j] = p*inverse % modulus
    basis, pivots = span([fmpq_poly(1)]+list(normalized.values()), d)
    ratio_span = len(basis)
    while True:
        check_deadline(deadline)
        if max_dimension is not None and len(basis) > max_dimension:
            report = dict(field_degree=d, raw_coefficient_span=len(raw_basis), ratio_coefficient_span=ratio_span,
                          examined_span_dimension=len(basis), max_dimension=max_dimension,
                          normalization_parameter_degree=selected, input_parameter_degree=max(coeffs),
                          seconds=monotonic()-began, reason='Generated subfield exceeds bounded determinant dimension')
            progress('coefficient_subfield_unsupported', **report)
            return dict(zero=False, supported=False, report=report)
        products = [(a*b) % modulus for i, a in enumerate(basis) for b in basis[i:]]
        enlarged, enlarged_pivots = span(basis+products, d)
        if len(enlarged) == len(basis): break
        basis, pivots = enlarged, enlarged_pivots
    e = len(basis)
    if d % e: raise ValueError('Subfield dimension does not divide field dimension')
    # These exact identities are part of construction, not a separate replay.
    coefficient_coordinates = {j: coordinates(p, basis, pivots) for j, p in normalized.items()}
    table = [[coordinates((a*b) % modulus, basis, pivots) for b in basis] for a in basis]
    report = dict(field_degree=d, raw_coefficient_span=len(raw_basis), ratio_coefficient_span=ratio_span,
                  subfield_degree=e, norm_power=d//e, normalization_parameter_degree=selected,
                  input_parameter_degree=max(coeffs), seconds=monotonic()-began)
    progress('coefficient_subfield', **report)
    return dict(zero=False, supported=True, modulus=modulus, scalar=scalar, basis=basis, coordinates=coefficient_coordinates,
                multiplication=table, report=report)


def norm(analysis, deadline=None, progress=lambda *a, **k: None, max_dimension=8):
    """Division-free multiplication-matrix determinant in the reduced field."""
    began = monotonic()
    if analysis['zero']: return fmpq_poly(0), dict(subfield_degree=0, seconds=monotonic()-began)
    if not analysis.get('supported', True): raise ValueError('Unclosed coefficient subfield exceeds supported dimension')
    e = len(analysis['basis'])
    if e > max_dimension: raise ValueError('Reduced field exceeds bounded subset determinant')
    degree = analysis['report']['input_parameter_degree']
    coefficient_polynomials = []
    for k in range(e):
        values = [fmpq(0)]*(degree+1)
        for j, coefficients in analysis['coordinates'].items(): values[j] = coefficients[k]
        coefficient_polynomials.append(fmpq_poly(values))
    table = analysis['multiplication']; matrix = [[fmpq_poly(0) for _ in range(e)] for _ in range(e)]
    for i in range(e):
        for j in range(e):
            check_deadline(deadline)
            matrix[i][j] = sum((coefficient_polynomials[k]*table[k][j][i] for k in range(e)), fmpq_poly(0))
    progress('subfield_matrix', dimension=e, seconds=monotonic()-began)
    determinants = {0: fmpq_poly(1)}; products = 0
    for mask in range(1 << e):
        check_deadline(deadline)
        i = mask.bit_count()
        if i == e: continue
        previous = determinants.pop(mask)
        for j in range(e):
            if mask & (1 << j): continue
            value = previous*matrix[i][j]; products += 1
            if (mask >> (j+1)).bit_count() % 2: value = -value
            target = mask | (1 << j)
            determinants[target] = determinants.get(target, fmpq_poly(0))+value
        if mask and mask % 16 == 0: progress('subfield_determinant', mask=mask, products=products, seconds=monotonic()-began)
    result = determinants[(1 << e)-1]
    report = dict(analysis['report'], output_parameter_degree=result.degree(), polynomial_products=products,
                  norm_seconds=monotonic()-began)
    progress('subfield_norm', **report)
    return result, report
