"""Read algebraic numbers with exactly the FLINT ordering used by the Atlas."""
from fractions import Fraction
from functools import lru_cache, reduce
import operator
import os
from pathlib import Path
import re
import sys


def _engine_directory():
    if "SRP_EXACT_ENGINE" in os.environ:
        candidates = [Path(os.environ["SRP_EXACT_ENGINE"]).expanduser()]
    else:
        candidates = [Path(__file__).resolve().parents[1] / "swift-one-experimental/vendor"]
    for path in candidates:
        if (path / "one_parameter/roots_exact.py").is_file():
            return path
    raise ImportError("Missing bundled root reader in swift-one-experimental/vendor.")


ENGINE = _engine_directory()
sys.path.insert(0, str(ENGINE))
from one_parameter.roots_exact import parse as _indexed_root
from algebraic import A, cosine, sine


def _form(tokens):
    token = next(tokens, None)
    if token is None or token == ")":
        raise ValueError("Incomplete exact expression")
    return _form_contents(tokens) if token == "(" else token


def _form_contents(tokens):
    items = []
    for token in tokens:
        if token == ")":
            return items
        items.append(_form_contents(tokens) if token == "(" else token)
    raise ValueError("Unclosed exact expression")


def _evaluate(form, names):
    if isinstance(form, str):
        return names[form] if form in names else A(Fraction(form))
    op, *args = form
    if op == "let":
        bindings, body = args
        local = {key: _evaluate(value, names) for key, value in bindings}
        return _evaluate(body, {**names, **local})
    values = [_evaluate(arg, names) for arg in args]
    if op == "^" and len(values) == 2:
        if values[1] == A(Fraction(1, 2)):
            return values[0].sqrt()
        if values[1] == 2:
            return values[0]*values[0]
    if op == "+":
        return sum(values, A())
    if op == "*":
        return reduce(operator.mul, values, A(1))
    if op == "-" and len(values) == 1:
        return -values[0]
    if op in ("-", "/") and len(values) == 2:
        return (operator.sub if op == "-" else operator.truediv)(*values)
    raise ValueError(f"Unsupported exact Atlas operation {op!r}")


@lru_cache(maxsize=16384)
def parse_exact(text):
    text = text.strip()
    if text.startswith("PolynomialRootIndexed("):
        return _indexed_root(text)
    if text.startswith("(- PolynomialRootIndexed(") and text.endswith(")"):
        return -parse_exact(text[3:-1])
    if not text.startswith("("):
        return A(Fraction(text))
    tokens = iter(re.findall(r"\(|\)|[^\s()]+", text))
    form = _form(tokens)
    if next(tokens, None) is not None:
        raise ValueError("Trailing terms in exact expression")
    return _evaluate(form, {})
