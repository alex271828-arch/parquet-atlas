"""Attach shared geometric consequences without changing a chart's coordinates.

Only native necessary covers use this adapter. Exact reconstruction recorders
retain their original operation/closure sequence. Added tests contain no new
variables or sphere signs, so saved parameter boxes retain their meaning.
"""
from flint import arb
from types import MappingProxyType


def exact_interval(value):
    a, b = value
    return (arb(a.numerator)/a.denominator
            + arb(b.numerator)/b.denominator*arb(5).sqrt())


def distance(lib, program, application, known, endpoints):
    lib.bar(program, *application.operands,
            *endpoints(exact_interval(application.exact_parameters[0])))


def coplanarity(lib, program, application, known, endpoints):
    lib.coplanar(program, *application.operands)


def contradiction(lib, program, application, known, endpoints):
    # A proved contradiction in the common fact data excludes this entire
    # input domain. Encode it as an impossible constant bar, not a tolerance.
    v = min(known)
    lib.bar(program, v, v, 1., 1.)


NATIVE_EFFECTS = MappingProxyType({
    'distance': distance,
    'coplanarity': coplanarity,
    'contradiction': contradiction,
})


class Constraints:
    def __init__(self, faces):
        from geometric_rules import facts
        self.applications = facts(faces)['applications']
        unsupported = {a.kind for a in self.applications} - NATIVE_EFFECTS.keys()
        if unsupported:
            raise ValueError('Unsupported native rule effects: '+', '.join(sorted(unsupported)))
        self.applied = set()

    def attach(self, lib, program, known, endpoints):
        for application in self.applications:
            if application in self.applied or not known:
                continue
            if set(application.operands) <= known:
                NATIVE_EFFECTS[application.kind](lib, program, application, known, endpoints)
                self.applied.add(application)


def for_native(lib, faces, whole):
    # Unsupported chord fields leave the old full-domain program available.
    # They are never converted into an empty result.
    if not whole or not hasattr(lib, 'coplanar') or any(len(f) not in (3,4,5,6) for f in faces):
        return None
    return Constraints(faces)
