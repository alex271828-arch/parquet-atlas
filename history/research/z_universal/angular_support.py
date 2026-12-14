"""Necessary corrected-length test for a reduced map on T, R, P, A, Z.

Call phase.install() before viable(code). Work entirely on the base.
A positive correction at a 3 replaces it by 66. A wheel radius can
have length zero. Its two 6 sectors then coalesce into one 3 on each
bank. All other old lengths stay positive.
"""
from itertools import product

from census import CoreTopology
from length_test import feasible
from stages.support import equations, slots


def face_signs(t, face, edge, cut, tips, ends):
    """List the possible signs seen by one triangular-grid face.

    Each zero side joins two active wheel tips or an active tip to
    an existing 566 end.  At a tip both sides may vanish independently.
    """
    sides = {d: edge[min(d, t.twin[d])] for d in face}
    choices = sorted({cut[d] for d in face if d in cut})
    for signs in product((False, True), repeat=len(choices)):
        active = {i for i, present in zip(choices, signs) if present}
        clipped = {d for d in face if cut.get(d) in active}
        wheels = clipped & tips
        contacts = [d for d in face
                    if (d in wheels and t.follow[d] in wheels | ends)
                    or (t.follow[d] in wheels and d in ends)]
        for zeros in product((False, True), repeat=len(contacts)):
            gone = {d for d, zero in zip(contacts, zeros) if zero}
            # Each zero side contributes one 3 in place of the
            # outgoing 6 at its start and the incoming 6 at its end.
            word = []
            for d in face:
                if d in clipped:
                    if t.prev[d] not in gone:
                        word.append(6)
                    word.append(3 if d in gone else 6)
                elif t.prev[d] not in gone:
                    word.append(3 if d in gone else t.label[d])
            if len(word) not in (3, 4):
                continue
            assert sorted(word) in ([3, 3, 3], [3, 3, 6, 6])
            z = len(word) == 4 and word[0] != word[2]
            yes = active | {sides[d] for d in face if d not in gone}
            no = set(choices) | set(sides.values())
            yield frozenset(yes), frozenset(no - yes), z


def consistent(cols, clauses):
    """Choose a support satisfying every local sign condition.

    Each clause is an OR of pairs (required positive, required zero).
    Consequences common to all remaining alternatives can be imposed
    immediately. A negative linear feasibility test discards the branch.
    """
    def visit(yes, no, pending):
        while True:
            if yes & no:
                return False
            new_yes, new_no = set(), set()
            rest = []
            for clause in pending:
                options = [(p - yes, q - no) for p, q in clause
                           if not (p & no or q & yes)]
                if not options:
                    return False
                if (set(), set()) in options:
                    continue
                new_yes.update(frozenset.intersection(*(p for p, q in options)))
                new_no.update(frozenset.intersection(*(q for p, q in options)))
                rest.append(options)
            if not new_yes and not new_no:
                break
            yes, no, pending = yes | new_yes, no | new_no, rest
        if not feasible(cols, yes, no):
            return False
        if not rest:
            return True
        chosen = min(rest, key=len)
        rest.remove(chosen)
        return any(visit(yes | p, no | q, rest) for p, q in chosen)

    return visit(set(), set(), clauses)


def viable(code, require_z=True):
    """Test the sign conditions of all five words in the original map."""
    t = CoreTopology(code)
    old = (d for d, e in enumerate(t.twin) if d < e)
    edge = {d:i for i, d in enumerate(old)}
    cut, wheels, n = slots(t, code, len(edge))
    wheel_cols = {i for p in wheels for i in p}
    tips = {d for d, i in cut.items() if i in wheel_cols}
    ends = {d for s in t.stars if sorted(t.label[h] for h in s) == [5, 6, 6]
            for d in s if t.label[d] == 6}

    empty = frozenset()
    clauses = []
    for p in wheels:
        clauses.append([(empty, frozenset(p)), (frozenset(p), empty)])
    for s in t.stars:
        if len(s) == 4 and all(d in cut for d in s):
            # At 3333 at most one diagonal can be present.
            clauses.append([(empty, frozenset([cut[d]])) for d in s[:2]])

    marks = []
    for f in t.faces:
        if t.label[f[0]] in (4, 5):
            permanent = frozenset(edge[min(d, t.twin[d])] for d in f)
            clauses.append([(permanent, empty)])
        else:
            rows = list(face_signs(t, f, edge, cut, tips, ends))
            clauses.append([(yes, no) for yes, no, z in rows])
            marks.extend((yes, no) for yes, no, z in rows if z)
    if require_z:
        if not marks:
            return False
        clauses.append(marks)
    return consistent(equations(t, edge, cut, wheels, n), clauses)
