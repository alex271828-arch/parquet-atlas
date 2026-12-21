"""Compile implications on the triangle-side cosines by exact algebraic arithmetic."""
from pathlib import Path
from itertools import product
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'core'))
from forced import separated
from metric import C, S, polygon, pool, need, Reject


def decode(w):
    return tuple(ord(c) - 48 for c in w)


def evaluate(w, i=None, j=None, separate=False):
    try:
        z = separated(w, i, j) if separate else polygon(w, i, j)
        if len(w) > 3:
            for a, b, k in zip(w, w[1:] + w[:1], z):
                g = C[a]*C[b] - S[a]*S[b]*pool[k]
                need((1 - 2*g).sgn() in (0,1))
        return z
    except Reject:
        return None


def generate(words, limit):
    chosen = sorted({z for w in words if len(w) == 3 for z in evaluate(w)})
    code = {v: k+1 for k, v in enumerate(chosen)}
    print(len(chosen))
    for w in words:
        def emit(values):
            print(*([code.get(a, 0) for a in values] if values else [-1]*len(w)))
        if len(w) == 3:
            emit(evaluate(w))
        elif len(w) == 4:
            for i in chosen:
                emit(evaluate(w, i))
        else:
            for apart, i, j in product((False, True), chosen, chosen):
                if max(code[i], code[j]) > limit:
                    print(0, 0, 0, 0, 0)
                else:
                    emit(evaluate(w, i, j, apart))


if __name__ == '__main__':
    first = sys.stdin.read()
    n, *words = first.split()
    assert int(n) == len(words)
    print(first)
    generate(list(map(decode, words)), int(sys.argv[1]))
