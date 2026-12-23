"""Exact rational marked-face walk test of Lemma 14."""
from fractions import Fraction


def canonical(word):
    word = tuple(word)
    return min(t[i:] + t[:i] for t in (word, word[::-1]) for i in range(len(t)))


def angle(size):
    return Fraction(size - 2, size)


def exposed_interval(n, p, remaining):
    lengths = tuple(map(angle, remaining))
    total = sum(lengths)
    return (max(0, 2 * max(lengths) - total, abs(angle(n) - angle(p))),
            min(1, total, angle(n) + angle(p), 2 - angle(n) - angle(p)))


def marked_graph(links, n):
    words = {}
    for link in links:
        for orientation in (link, link[::-1]):
            for index, value in enumerate(orientation):
                if value == n:
                    words[orientation[index:] + orientation[:index]] = link
    states = sorted(words)
    incoming = [exposed_interval(n, word[1], word[2:]) for word in states]
    outgoing = [exposed_interval(n, word[-1], word[1:-1]) for word in states]
    adjacency = []
    for i, word in enumerate(states):
        successors = 0
        for j, other in enumerate(states):
            if (word[-1] == other[1] and
                    max(outgoing[i][0], incoming[j][0]) <=
                    min(outgoing[i][1], incoming[j][1])):
                successors |= 1 << j
        adjacency.append(successors)
    return states, words, adjacency


def impossible_markings(links, n):
    states, owners, adjacency = marked_graph(links, n)
    witnesses = []
    for index, word in enumerate(states):
        reachable = 1 << index
        layers = [1]
        for _ in range(n):
            following = 0
            while reachable:
                bit = reachable & -reachable
                following |= adjacency[bit.bit_length() - 1]
                reachable -= bit
            reachable = following
            layers.append(reachable.bit_count())
        if not (reachable >> index) & 1:
            witnesses.append(dict(link=list(owners[word]), face=n,
                                  marked_word=list(word), state_count=len(states),
                                  reachable_layer_counts=layers,
                                  final_reachable_words=[list(w) for j, w in enumerate(states)
                                                         if (reachable >> j) & 1]))
    return witnesses


def reduce_links(links):
    active = {canonical(w) for w in links}
    rounds = []
    while active:
        witnesses = [w for n in sorted({n for link in active for n in link})
                     for w in impossible_markings(active, n)]
        removed = {tuple(w['link']) for w in witnesses}
        if not removed:
            break
        rounds.append(dict(removed_links=[list(w) for w in sorted(removed)],
                           witnesses=witnesses))
        active -= removed
    return sorted(active, key=lambda w: (len(w), w)), rounds
