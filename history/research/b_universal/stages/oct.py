"""Largest label 8. Enumerate reduced angular fans before developing cores.

The first phase uses no PP list or PP closure search. The optional replay of
the separate continuous-ring exclusion is on the original uncontracted link,
where it is known. No such ring contributes to any base in this pass.

The only incomplete reduced disk is the alternating Z,R crown. At each foot
of a wall junction the sectors 3,4 can only change by splitting a 3434.
That requires scaled interior fold cosine -1/2, whereas the 468 at the top
forces -sqrt(2)/2. Thus the crown persists in every realization above this
base. Replace it by the octagonal section (the crown lemma in eight.tex).
This retains B and decreases the number of faces.

If the search missed a least such PP, every octagon in its base would have
to be an open crown. Its smaller parent has one of our direct bases. Each
such base admits only bevel insertions on 8--8 edges, and at least one is
required for B. No inserted bevel can touch the replacement seat, since its
4,6 at a corner plus the new crown's 3,4 would make 360 degrees. Thus some
bevel on two other octagons survives. No new 66 pair or wheel is introduced
by reattachment (the seam sees only 33 or 44 and the parent has no P).
Suppressing that bevel produces adjacent octagons, contradicting all crowns.
"""
from pathlib import Path
import sys

from flint import ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from eight import eight as E
from ten.assemble import bad
from census import CoreTopology, bevels, phase
from openings import dart_actions
import parquet_pass_b_empty_octagons as cube


def rings():
    """The exact anchored octagon rings, without writing a belt catalogue."""
    a = E.anchor
    graph = {f: tuple(g for g in a.FANS
                      if (f[-1], g[0]) in E.PAIRS and a.match(f, g)) for f in a.FANS}
    words = a.representatives(a.closed_rings(graph, 8))
    assert len(words) == a.dihedral_counts(graph, 8)['up_to_dihedral']
    unanchored = [w for w in words if all(len(f) == 3 for f in w)]
    assert len(unanchored) == len(E.quad.belt_rings()) == 9
    for w in words:
        if any(len(f) == 2 for f in w) and a.hinges(w) is not None:
            yield w


def reduced():
    """Only the unreduced local patterns I, II and III are forbidden."""
    a = E.anchor
    raw, free = set(), []
    with ctx.workprec(224):
        for i, ring in enumerate(rings(), 1):
            layers = a.firstlayers((i, ring))['layers']
            if not layers:
                continue
            spokes = a.layer_spokes(E.OCT, ring)
            test = E.tests(tuple(E.ball(x) for pair in spokes for x in pair))
            frames = a._frames(ring, a.hinges(ring), E.OCT)
            for e, b in layers:
                if not E.rim_pass(E.rim(e, b), test, True):
                    continue
                layer = dict(edge_words=e, corner_words=b)
                try:
                    root = E.encode(a.first_disk(layer, frames, E.OCT))
                except (a.IncompatiblePanels, E.Invalid):
                    continue
                stack = [root]
                while stack:
                    fs = stack.pop()
                    try:
                        s = a.IntervalSurface(fs)
                    except E.Invalid:
                        continue
                    if bad(s):
                        continue
                    if not s.starts:
                        assert len(s.rays) - len(s.halfedges)//2 + len(fs) == 2
                        raw.add(E.map_code([(f.ring, f.word) for f in fs], None))
                        continue
                    move = a.pivot(s, False, words=E.WORDS)
                    if move is None:
                        assert fs == root
                        free.append((e, b))
                        continue
                    edge, options = move
                    stack.extend(s.advance(edge, option) for option in options)
    ((edges, corners),) = free
    assert corners == ((),)*8
    assert edges in (((4,)*4, (6,6,3,3))*4, ((6,6,3,3), (4,)*4)*4)
    return raw


def shells():
    """Independent exact realizations of the bases, using no optional bevels.

    Mark cube panels up to symmetry. A corner with j marked incident panels
    starts with 3 + (# mandatory incident bevels) - j sides and can have
    at most 6 - j after optional bevels. Five is attainable iff j <= 1.
    For a cupola the opposite panel alone can be marked. Keep it either
    way and try both the full and the truncated cupola.
    """
    for cupola in (False, True):
        group = list(cube.symmetries(cupola))
        choices = (0, 1 << cube.PANELS.index(cube.BOTTOM)) if cupola else range(64)
        for mark in choices:
            if mark != min(cube.move_mask(mark, g) for g, _ in group):
                continue
            if all((mark & fan).bit_count() > 1 for _, _, fan in cube.STARS):
                continue
            forced = 0
            for i, border in enumerate(cube.BORDER):
                if mark >> i & 1:
                    forced |= border
            shell, points = cube.cube_shell(mark, forced)
            for cut in ((False, True) if cupola else (False,)):
                fs = cube.attach_cupola(shell, points, cut) if cupola else shell
                yield E.map_code(fs, None)


def sites(code):
    """Check the hypotheses of the crown induction and the bevel rule."""
    t = CoreTopology(code)
    assert 5 not in t.label
    assert not any(sorted(t.label[d] for d in f) == [3, 6, 6, 6, 6] for f in t.faces)
    for s in t.stars:
        assert sorted(t.label[d] for d in s) in ([3,8,8], [4,6,8], [3,3,4,8], [3,4,4,4])
    edges = bevels.sites(code)
    assert edges == [d for d, e in enumerate(t.twin) if d < e and t.label[d] == t.label[e] == 8]
    at = {t.vid[j]: d for d in edges for j in (d, t.twin[d])}
    assert len(at) == 2*len(edges)
    acute = [tuple(t.vid[d] for d in f if t.label[d] == 3) for f in t.faces]
    assert any(q and sum(v not in at for v in q) <= 1 and
               len({at[v] for v in q if v in at}) == sum(v in at for v in q)
               for q in acute)
    return t, edges, at, acute


def bases(continuous=False):
    """Use the published continuous-ring exclusion as a lemma or replay it."""
    from stages import support
    if continuous:
        from eight.continuous import check_all
        with ctx.workprec(224):
            check_all(E.quad, E.WORDS, E.tests, E.rim, E.extend)
    phase.install()
    raw = reduced()
    found = {c for c in raw if support.viable(c)}
    assert found == set(shells())
    for code in found:
        sites(code)
    return found


def cores(code):
    """Bevel a subset independently. Keep exactly one acute tip on some face.

    The supplied shells have strict realizations. A sufficiently shallow
    bisector cut at the disjoint 388 ends inserts a rectangle and clips
    equilateral tips, exactly as at the 3,10,10 ends in ten/bevels.tex.
    No 5 occurs, hence no further ordinary opening is possible.
    """
    t, edges, at, acute = sites(code)
    actions = [{d: at[t.vid[g[d]]] for d in edges} for g in dart_actions(t)]
    visited, result = set(), set()
    for mask in range(1 << len(edges)):
        selected = frozenset(d for j, d in enumerate(edges) if mask >> j & 1)
        if selected in visited:
            continue
        visited.update(frozenset(g[d] for d in selected) for g in actions)
        if any(sum(at.get(v) not in selected for v in q) == 1 for q in acute):
            c = bevels.restore(code, sorted(selected))
            assert c not in result
            result.add(c)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print('Octagon bases', len(bases(continuous='--continuous' in sys.argv)))
