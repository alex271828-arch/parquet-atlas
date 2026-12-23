"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
import sympy as S
from sympy.polys.matrices import DomainMatrix


class UnsupportedFiniteSystem(RuntimeError):
    pass



def exact_constant_matrix(matrix, arithmetic=None):
    """A matrix over an actual algebraic field, never formal root generators.

    SymPy's automatic ``extension=True`` can treat CRootOf constants as
    transcendental generators. Rank and polynomial reduction in that domain
    would miss their minimal-polynomial identities. Ordinary rational and
    algebraic-field matrices retain the fast automatic path. A supplied
    ExactArithmetic may already contain every coefficient in its prepared
    field; exact cached membership then avoids reconstructing that field.
    """
    matrix = S.Matrix(matrix)
    values = list(matrix)
    if any(value.free_symbols or value.has(S.Float, S.nan, S.zoo, S.oo, -S.oo)
           or value.is_algebraic is False for value in values):
        raise UnsupportedFiniteSystem('Expected fixed exact algebraic matrix coefficients')
    if arithmetic is not None and any(not value.is_Rational for value in values):
        try:
            native = [[arithmetic._field_value(value) for value in row]
                      for row in matrix.tolist()]
        except (S.polys.polyerrors.CoercionFailed, S.polys.polyerrors.IsomorphismFailed,
                S.polys.polyerrors.NotAlgebraic, ValueError, NotImplementedError):
            # A missing prepared-field membership is only an optimization
            # failure. Construct the ordinary exact coefficient field below.
            pass
        else:
            return DomainMatrix(native, matrix.shape, arithmetic.K)
    automatic_error = None
    try:
        automatic = DomainMatrix.from_Matrix(matrix, extension=True).to_field()
    except (S.polys.polyerrors.BasePolynomialError, ValueError, NotImplementedError) as error:
        # Automatic compositum inference is an optimization, not the exact
        # coefficient contract. Some equivalent radical forms make that path
        # fail even when explicit algebraic-field construction succeeds.
        automatic_error = error
    else:
        if automatic.domain.is_QQ or automatic.domain.is_AlgebraicField:
            return automatic
    extensions = list(dict.fromkeys(value for value in values if not value.is_Rational))
    try:
        field = S.QQ.algebraic_field(*extensions)
        return DomainMatrix([[field.from_sympy(value) for value in row]
                             for row in matrix.tolist()], matrix.shape, field)
    except (S.polys.polyerrors.BasePolynomialError, NotImplementedError, ValueError) as error:
        raise UnsupportedFiniteSystem('Exact algebraic coefficient field unavailable') from (automatic_error or error)

