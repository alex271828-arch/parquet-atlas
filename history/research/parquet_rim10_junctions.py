"""Match the two ends of surviving whole-face strips at each of three bridges."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from itertools import product

from parquet_layer_links import fold_cosine, fold_id
from parquet_mixed_chains import tri_cos
from parquet_octagon_rim import RimVertex, finite_menu
from parquet_rim8_fold_walk import _meet
from parquet_rim10_open_walk import _face_words, ports_permit
from parquet_rim8_incidence import reverse_arc, rim_orbits
from parquet_rim8_layer_links import exposed_slot_chain, has_link, spoke_pairs
from parquet_rim10_strips import adjacent_folds, entered_fold, reflected_assignment, reverse_vertices, strip_vertices
from parquet_sixty_acute_rims import CATALOGUE


@dataclass(frozen=True, order=True)
class FaceSlot:
    # The full word starts at the first prescribed corner in strip order.
    word: tuple
    prescribed: int
    incoming: int
    outgoing: int

    def reverse(self):
        m, w = self.prescribed, self.word
        return FaceSlot(tuple(w[(m-1-i) % len(w)] for i in range(len(w))),
                        m, self.outgoing, self.incoming)

    def outer(self):
        return self.word[:self.prescribed-1:-1], self.incoming


@dataclass(frozen=True, order=True)
class End:
    # Slots run toward the junction. Include the nearest earlier face having
    # at least two outer corners as a boundary anchor for the local link test.
    sector: int
    slots: tuple


def end_signature(n, path, edges, corners):
    spokes = spoke_pairs(path, n)
    slots = []
    for j, corner in enumerate(corners):
        if corner:
            slots.append(FaceSlot(corner[:1]+corner[:0:-1], 1, *spokes[j]))
        if j < len(edges):
            slots.append(FaceSlot(edges[j], 2, spokes[j][1], spokes[j+1][0]))
    for j in reversed(range(len(slots)-1)):
        if len(slots[j].word)-slots[j].prescribed >= 2:
            return End(path[-1][-1], tuple(slots[j:]))
    return End(path[-1][-1], tuple(slots))


def serialize_end(end):
    return {"bridge_corner":end.sector, "faces_toward_bridge":[
        {"rooted_word":s.word, "consecutive_prescribed_corners":s.prescribed,
         "incoming_fold_cosine":repr(fold_cosine(s.incoming)),
         "outgoing_fold_cosine":repr(fold_cosine(s.outgoing))} for s in end.slots]}


@cache
def bridge_words(left, middle, right):
    """Allowed rooted bridge words after forced face identity and local links.

    Each supplied end is oriented toward the bridge. When the prescribed
    bridge interval is a whole face, its remaining side pairs the two
    terminal spoke rays. Both end slots must then be the same maximal
    polygon, with the same fold along its single shared side with the bridge.
    """
    before = left.slots
    after = tuple(s.reverse() for s in reversed(right.slots))
    a, b = before[-1], after[0]
    segment = (left.sector, *middle, right.sector)
    survivors = []
    for word in CATALOGUE.corner_words(segment[0]):
        if word[:len(segment)] != segment:
            continue
        if len(word) == len(segment):
            if a.outgoing != b.incoming:
                continue
            if a.word[a.prescribed:] + a.word[:a.prescribed] != b.word:
                continue
            m = a.prescribed + b.prescribed
            # Every merged slot in these controls and decagonal strips has
            # two or more residual corners. A shorter arc needs separate gluing.
            assert len(a.word) >= m+2
            joined = before[:-1] + (FaceSlot(a.word, m, a.incoming, b.outgoing),) + after[1:]
        else:
            joined = before + (FaceSlot(word, len(segment), a.outgoing, b.incoming),) + after
        assert all(l.outgoing == r.incoming for l,r in zip(joined, joined[1:]))
        vertices = exposed_slot_chain([s.outer() for s in joined])
        if not all(has_link(v) for v in vertices):
            continue
        if not all(adjacent_folds(u,v) for u,v in zip(vertices, vertices[1:])):
            continue
        if not all(entered_fold(u,v) for chain in (vertices, reverse_vertices(vertices))
                   for u,v in zip(chain, chain[1:])):
            continue
        survivors.append(word)
    return tuple(survivors)


@cache
def serialized_port(port):
    return (port[0],repr(fold_cosine(port[1])))


def junction_census(n, paths, by_path, witness_assignments=None):
    """Require one consistent rooted strip assignment at all three seams.

    by_path is keyed by the oriented path (a tuple of states); each value
    lists the surviving (edges,corners) assignments in the supplied order.
    Signature numbers and assignment numbers in the export start at one.
    Each supplied witness_assignments[rim] is a triple of such assignment
    numbers, read independently from a geometrically realized marking.
    """
    ends, assignments = [], []
    for path in paths:
        choices = []
        for edges, corners in by_path[path]:
            left = end_signature(n, reverse_arc(path), *reflected_assignment(edges,corners))
            right = end_signature(n, path, edges,corners)
            for end in (left, right):
                if end not in ends:
                    ends.append(end)
            choices.append((ends.index(left)+1, ends.index(right)+1))
        assignments.append(choices)

    bridge_data, contacts, valid_ports = [], {}, defaultdict(set)
    middles = ((6,6),(3,))
    for middle in middles:
        allowed = {}
        for i, end1 in enumerate(ends,1):
            for j, end2 in enumerate(ends,1):
                words = bridge_words(end1, middle, end2)
                reverse = bridge_words(end2, middle, end1)
                m = 2+len(middle)
                assert {tuple(w[(m-1-k) % len(w)] for k in range(len(w))) for w in words} == set(reverse)
                if words:
                    passes = []
                    for word in words:
                        ports = bridge_contacts(n, end1, middle, end2, word)
                        if not ports:
                            continue
                        for u,v in ports:
                            allowed.setdefault(((i,u),(j,v)), word)
                            valid_ports[i].add(u)
                            valid_ports[j].add(v)
                        passes.append({"word":word, "allowed_contact_pairs":[
                            [serialized_port(a), serialized_port(b)] for a,b in sorted(ports)]})
                    if passes:
                        bridge_data.append({"middle":middle, "ends":(i,j), "word_options":passes})
        contacts[middle] = allowed

    # One strip assignment and one of its paired end-fold walks must serve
    # both junctions. A continuous port is evaluated only on the finite
    # values presented by the neighbouring bridge fans.
    moves = []
    for path, pair_labels in zip(paths,assignments):
        options = defaultdict(list)
        for ix, ((edges,corners),(l,r)) in enumerate(zip(by_path[path],pair_labels),1):
            chain = strip_vertices(n,path,edges,corners)
            for a,b in product(sorted(valid_ports[l]), sorted(valid_ports[r])):
                if ports_permit(chain,a,b):
                    options[((l,a),(r,b))].append(ix)
        moves.append(options)

    @cache
    def following(previous, panel, middle):
        return tuple(p for p in moves[panel] if (previous,p[0]) in contacts[middle])

    def find_matching(ids, required=None):
        a,b,c = ids
        for first in moves[a]:
            if required and required[0] not in moves[a][first]:
                continue
            for second in following(first[1],b,(6,6)):
                if required and required[1] not in moves[b][second]:
                    continue
                for third in following(second[1],c,(6,6)):
                    if required and required[2] not in moves[c][third]:
                        continue
                    if (third[1],first[0]) in contacts[(3,)]:
                        return first,second,third
        return None

    counts = Counter()
    verified = set()
    passed = []
    quadrivalent = [any(len(s)==3 for s in p) for p in paths]
    for ids in rim_orbits(paths):
        if not all(by_path[paths[i]] for i in ids):
            continue
        rim = tuple(i+1 for i in ids)
        if witness_assignments is not None and rim in witness_assignments:
            assert find_matching(ids,witness_assignments[rim]) is not None, (rim,witness_assignments[rim])
            verified.add(rim)
        matching = find_matching(ids)
        if matching:
            key = "quadrivalent" if any(quadrivalent[i] for i in ids) else "trivalent"
            counts[key] += 1
            passed.append({"rim":tuple(i+1 for i in ids),
                           "one_compatible_strip_assignment_per_arc":tuple(
                               moves[i][m][0] for i,m in zip(ids, matching)),
                           "correlated_strip_ports":[(serialized_port(a[1]),serialized_port(b[1]))
                                                     for a,b in matching],
                           "bridge_words":[contacts[m][matching[j][1],matching[(j+1)%3][0]]
                                           for j,m in enumerate(((6,6),(6,6),(3,)))]})
    assert witness_assignments is None or verified == set(witness_assignments)
    return {"scope":"local bridge links and exact port folds with a common strip assignment and port pair at each arc",
            "witness_assignments_verified":len(verified),
            "end_signature_orientation":"toward the bridge; last face touches its terminal spoke",
            "end_signatures":[serialize_end(e) for e in ends],
            "assignment_end_signatures":[{"arc":i,"ends_by_assignment":v}
                                         for i,v in enumerate(assignments,1)],
            "allowed_bridges":bridge_data,"counts":dict(sorted(counts.items())),
            "admitted_rims":passed}


@cache
def _blank_bridge_contact(n, end):
    """Prescribed port at the far end of the opposite strip's coincident face."""
    slot = end.slots[-1]
    if slot.prescribed == 2:
        # The opposite strip reaches the second vertex of this decagon edge.
        # Its outgoing edge there is already covered by the side panel.
        assert slot.word == (n,)*n and end.sector == 3
        return (n, fold_id(tri_cos(n,n,3,True)))
    # Across the interior-side spoke of this corner rectangle lies the
    # last edge facet, rooted at the preceding panel vertex. Its corner
    # immediately after the two prescribed ones belongs to the port.
    neighbor = end.slots[-2]
    assert slot.word == (4,)*4 and neighbor.prescribed == 2
    return (neighbor.word[2], slot.incoming)


@cache
def bridge_contacts(n, left, middle, right, word):
    """Port pairs compatible with this rooted bridge word and its local folds."""
    m = len(middle)+2
    if len(word) == m:
        return frozenset(((_blank_bridge_contact(n,right),_blank_bridge_contact(n,left)),))
    left_face, right_face = left.slots[-1], right.slots[-1]
    l = left_face.outer()[0][-1]
    r = right_face.outer()[0][-1]
    outgoing = left_face.outgoing
    incoming = right_face.outgoing
    rest = word[:m-1:-1]
    if len(rest) == 1:
        vertices = (RimVertex((l,rest[0],r),(outgoing,incoming)),)
    else:
        assert len(rest) == 2
        vertices = (RimVertex((l,rest[0]),(outgoing,)), RimVertex((rest[1],r),(incoming,)))
    menus = [finite_menu(v) for v in vertices]
    assert all(menu is not None for menu in menus)
    pairs = set()
    for states in product(*menus):
        if any(not _meet(a,b) for a,b in zip(states,states[1:])):
            continue
        first, last = states[0], states[-1]
        for a,b in product(CATALOGUE.neighbors(first[0]), CATALOGUE.neighbors(last[2])):
            # Artificial breaks at the two outer ends impose only the known
            # interval on each consecutive exterior facet.
            if _face_words(((a,0,a,0,False),) + states + ((b,0,b,0,False),)):
                pairs.add(((a,first[1]),(b,last[3])))
    return frozenset(pairs)
