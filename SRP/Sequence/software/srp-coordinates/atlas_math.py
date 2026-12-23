"""Typeset the exact coordinate script's expression language as native MathML.

All expressions are parsed, never evaluated. Only generated tags and validated
scalar tokens reach the HTML. The exporter can intern the returned strings,
since most coordinate cells are shared across many realizations.
"""

import ast
from fractions import Fraction
from functools import lru_cache
from html import escape
import math
import re

MATHML = '<math xmlns="http://www.w3.org/1998/Math/MathML">'
_ADD, _MULT, _SIGN, _POWER, _ATOM = range(5)


def _row(*parts):
    return parts[0] if len(parts) == 1 else '<mrow>' + ''.join(parts) + '</mrow>'


def _op(text):
    return '<mo>' + escape(text) + '</mo>'


def _fence(left, inside, right):
    return _row(_op(left), inside, _op(right))


def _number(text):
    return '<mn>' + escape(str(text)) + '</mn>'


def _power(base, exponent):
    return '<msup>' + base + exponent + '</msup>'


def _math(markup, *, displayed=False):
    # A standalone equation has room for full-size numerators and radicals.
    opening = MATHML[:-1] + ' displaystyle="true">' if displayed else MATHML
    return opening + markup + '</math>'


def _symbol(name):
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9]*', name):
        raise ValueError(f'Invalid algebraic symbol {name!r}')
    indexed = re.fullmatch(r'([A-Za-z]+)([0-9]+)([A-Za-z]*)', name)
    if indexed:
        base, index, component = indexed.groups()
        sub = _number(index)
        if component:
            sub = _row(sub, _op(','), '<mi>' + component + '</mi>')
        return '<msub><mi>' + base + '</mi>' + sub + '</msub>'
    return '<mi>' + name + '</mi>'


def _rational(value):
    value = Fraction(value)
    magnitude = _number(abs(value.numerator))
    if value.denominator != 1:
        magnitude = '<mfrac>' + magnitude + _number(value.denominator) + '</mfrac>'
    return _row(_op('−'), magnitude) if value < 0 else magnitude


def _decimal(text):
    """Typeset exact decimal digits, including scientific notation."""
    match = re.fullmatch(r'([+-]?)(\d+(?:\.\d*)?|\.\d+)(?:[eE]([+-]?\d+))?', text)
    if not match:
        raise ValueError(f'Invalid decimal {text!r}')
    sign, mantissa, exponent = match.groups()
    number = _number(mantissa)
    if exponent is not None:
        number = _row(number, _op('×'), _power(_number(10), _rational(int(exponent))))
    return _row(_op('−'), number) if sign == '-' else number


def _group(form, precedence):
    markup, level = form
    return _fence('(', markup, ')') if level < precedence else markup


def _unsigned(node):
    negative = False
    while isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        negative ^= isinstance(node.op, ast.USub)
        node = node.operand
    return negative, node


def _infix(node, source):
    if isinstance(node, ast.Name):
        return _symbol(node.id), _ATOM
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        text = ast.get_source_segment(source, node)
        if not text or not re.fullmatch(r'\d+(?:\.\d*)?(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?', text):
            raise ValueError(f'Invalid numerical literal in {source!r}')
        return _decimal(text), _MULT if 'e' in text.lower() else _ATOM
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        negative, inner = _unsigned(node)
        form = _infix(inner, source)
        return (_row(_op('−'), _group(form, _SIGN)), _SIGN) if negative else form
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == 'sqrt' and len(node.args) == 1 and not node.keywords):
        value = _infix(node.args[0], source)[0]
        return '<msqrt>' + value + '</msqrt>', _ATOM
    if not isinstance(node, ast.BinOp):
        raise ValueError(f'Unsupported expression in coordinate presentation: {source!r}')

    if isinstance(node.op, ast.Div):
        ln, left = _unsigned(node.left)
        rn, right = _unsigned(node.right)
        frac = '<mfrac>' + _infix(left, source)[0] + _infix(right, source)[0] + '</mfrac>'
        return (_row(_op('−'), frac), _SIGN) if ln != rn else (frac, _ATOM)
    if isinstance(node.op, ast.Pow):
        base = _infix(node.left, source)
        # (a**b)**c and a**(b**c) have different meanings.
        markup = _group(base, _ATOM)
        return _power(markup, _infix(node.right, source)[0]), _POWER
    if isinstance(node.op, (ast.Add, ast.Sub)):
        negative, right = _unsigned(node.right)
        subtract = isinstance(node.op, ast.Sub) != negative
        lhs = _infix(node.left, source)[0]
        rhs = _infix(right, source)
        return _row(lhs, _op('−' if subtract else '+'), _group(rhs, _MULT if subtract else _ADD)), _ADD
    if isinstance(node.op, ast.Mult):
        left, right = _infix(node.left, source), _infix(node.right, source)
        # A visible dot avoids a second number looking like additional digits.
        times = _op('·') if isinstance(node.right, ast.Constant) else _op('⁢')
        lhs = _group(left, _MULT)
        rhs = _fence('(', right[0], ')') if right[1] == _SIGN else _group(right, _MULT)
        return _row(lhs, times, rhs), _MULT
    raise ValueError(f'Unsupported arithmetic in coordinate presentation: {source!r}')


@lru_cache(maxsize=16384)
def _expression(text):
    text = text.strip()
    try:
        tree = ast.parse(text, mode='eval')
    except SyntaxError as exc:
        raise ValueError(f'Invalid coordinate expression {text!r}') from exc
    return _infix(tree.body, text)[0]


def expression_mathml(text):
    """One standalone inline MathML expression, suitable for an x, y or z cell."""
    return _math(_expression(str(text)))


def coordinate_mathml(triple):
    """An ordered Cartesian triple with mathematical punctuation."""
    x, y, z = triple
    coordinates = _row(_expression(str(x)), _op(','), _expression(str(y)), _op(','), _expression(str(z)))
    return _math(_fence('(', coordinates, ')'))


def _polynomial(coefficients, variable):
    """Coefficients in the script schema are ordered by ascending power."""
    terms = []
    for degree in range(len(coefficients) - 1, -1, -1):
        coefficient = Fraction(coefficients[degree])
        if not coefficient:
            continue
        if coefficient < 0 or terms:
            terms.append(_op('−' if coefficient < 0 else '+'))
        if not degree:
            terms.append(_rational(abs(coefficient)))
            continue
        if abs(coefficient) != 1:
            terms.extend((_rational(abs(coefficient)), _op('⁢')))
        terms.append(_power(variable, _number(degree)) if degree > 1 else variable)
    if not terms:
        raise ValueError('Zero cannot serve as a defining polynomial')
    return _row(*terms)


def _line(*parts):
    return '<p class="coord-equation">' + _math(_row(*parts), displayed=True) + '</p>'


def _root(record):
    name = _symbol(record['name'])
    approx = float(record['approximate'] if 'approximate' in record else record['approx'])
    if not math.isfinite(approx):
        raise ValueError('Nonfinite algebraic root approximation')
    selection = [name, _op('≈'), _decimal(format(approx, '.12g'))]
    interval = record.get('isolating_interval')
    if interval:
        lo, hi = map(Fraction, interval)
        if not lo < hi:
            raise ValueError('An isolating interval must have increasing endpoints')
        selection.extend((_op(','), '<mspace width=".6em"/>', _rational(lo), _op('<'), name, _op('<'), _rational(hi)))
    lines = [_line(*selection), _line(_polynomial(record['coefficients'], name), _op('='), _number(0))]
    if not interval:
        lines.append('<p>FLINT root index ' + str(int(record['flint_root_index'])) + '.</p>')
    return '<div class="coord-root">' + ''.join(lines) + '</div>'


def _isolated_system(record):
    names = record['names']
    centres = record['center']
    if len(names) != len(centres):
        raise ValueError('Number of box centres differs from the number of unknowns')
    radius = Fraction(record['radius'])
    if radius <= 0:
        raise ValueError('Expected a positive box radius')
    equations = ''.join(_line(_expression(eq), _op('='), _number(0)) for eq in record['equations'])
    inequalities = []
    for name, centre in zip(names, centres):
        centre = Fraction(centre)
        delta = _symbol(name)
        if centre:
            delta = _row(delta, _op('+' if centre < 0 else '−'), _rational(abs(centre)))
        inequalities.append(_line(_fence('|', delta, '|'), _op('≤'), '<mi>ρ</mi>'))
    return ('<div class="coord-system"><p>The parameters are the unique real solution '
            'of this system in the indicated closed box.</p>'
            '<details class="coord-system-details"><summary>Equations and isolating box</summary>'
            + equations + '<p>Box radius</p>' + _line('<mi>ρ</mi>', _op('='), _rational(radius))
            + ''.join(inequalities) + '</details></div>')


def definitions_html(constants):
    """Typeset all shared constants in their original dependency order.

    Higher-degree roots use the named variable directly in their polynomial
    equations. Closed rational boxes retain the exact radius and each centre.
    """
    blocks = []
    for constant in constants:
        kind = constant.get('kind')
        if kind in ('root', 'algebraic_root'):
            blocks.append(_root(constant))
        elif kind == 'isolated_real_system':
            blocks.append(_isolated_system(constant))
        else:
            blocks.append(_line(_symbol(constant['name']), _op('='), _expression(constant['expression'])))
    return ''.join(blocks)
