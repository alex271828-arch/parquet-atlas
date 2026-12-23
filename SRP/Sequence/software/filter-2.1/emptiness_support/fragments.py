"""Algebraic propagation on the map's own vertex links, without a pattern catalogue."""
import itertools
import math

from . import gram_circuit as algebra
from .star_model import model


def check(star_map):
    n, pairs, triples, trivalent = model(star_map)
    domains = [algebra.ANY] * n
    trace = []

    def narrow(variable, allowed, reason):
        before = domains[variable]
        domains[variable] = algebra.meet(before, allowed)
        if before != domains[variable]:
            trace.append({"variable": variable, "after": domains[variable], "rule": reason})
        return bool(domains[variable])

    def outcome(empty):
        result = dict(method="odd-circuit Gram propagation", status="empty" if empty else "undecided",
                      domain_updates=len(trace))
        if empty:
            result.update(scale=algebra.S, trace=trace, four_stars=pairs, five_star_minors=triples,
                          trivalent_pins=trivalent, marked_stars=star_map)
        return result

    for variable, size in trivalent:
        if not narrow(variable, (algebra.enc(algebra.ANGLE[size]),), ["trivalent", size]):
            return outcome(True)
    for variable, bound in algebra.odd_pins(algebra.graphs(pairs)):
        if not narrow(variable, (bound,) if bound is not None else (), ["odd circuit", bound]):
            return outcome(True)
    if not trace:
        return outcome(False)

    rules = []
    mirrors = []
    for x, y, sizes in pairs:
        a,b,c,d = [('s', k) for k in sizes]
        rules.append((('v', x), ('v', y), d, a, b, c))
        # At opposite rays with equal projections onto both remaining rays,
        # injectivity forces opposite (not equal) normal components.
        if a == b and c == d:
            mirrors.append((x, y, a, c))
        if a == d and b == c:
            mirrors.append((y, x, a, b))
    for x, y, z, sizes in triples:
        a,b,c = [('s', k) for k in sizes]
        rules.append((('v', x), ('v', y), ('v', z), a, b, c))
    for _ in range(14):
        previous = len(trace)
        for target, axis, a, b in mirrors:
            if domains[axis] == algebra.ANY:
                continue
            allowed = algebra.merge(box for t in domains[axis]
                                    for box in algebra.equal_projections(a,b,t))
            if not narrow(target, allowed, ["equal projections", axis, a, b]):
                return outcome(True)
        for x,y,z,a,b,c in rules:
            # Fix the other five scalar products and project onto the middle two rays.
            for target, inputs in ((z,(a,x,b,y,c)), (x,(a,z,y,b,c)), (y,(a,b,x,z,c))):
                if target[0] != 'v':
                    continue
                args = [domains[i] if kind == 'v' else ((kind,i),) for kind,i in inputs]
                if algebra.ANY in args or math.prod(map(len,args)) > 96:
                    continue
                allowed = algebra.merge(box for values in itertools.product(*args)
                                        for box in algebra.solve_minor(*values))
                if not narrow(target[1], allowed, ["Gram minor", inputs]):
                    return outcome(True)
        if len(trace) == previous:
            break
    return outcome(False)
