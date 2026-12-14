"""Find seed edges for which every possible panel has an impossible outer link."""
from itertools import product

from parquet_layer_links import outer_link


def blocking_edges(belt, edges, corners, spokes):
    """Certify local obstructions at panels between two nontriangular flanks.

    The center panel must have two trivalent seed endpoints. Its left flank
    contributes the third sector of its oriented word and its right flank
    the last sector. At an outer vertex the spoke dihedral equals the one
    at its seed end. Empty domains are handled by the whole-word census.
    """
    blocked = []
    n = len(belt)
    for i, domain in enumerate(edges):
        j = (i + 1) % n
        if any(corners[i]) or any(corners[j]) or not domain:
            continue
        left, right = edges[i - 1], edges[j]
        if not left or not right or any(len(w) == 3 for w in (*left, *right)):
            continue
        left_labels = sorted({w[2] for w in left})
        right_labels = sorted({w[-1] for w in right})
        left_fold, right_fold = spokes[i][1], spokes[j][0]
        failed_words = []
        for word in domain:
            failures = {}
            if len(word) == 3:
                chains = [(a, word[2], b) for a, b in product(left_labels, right_labels)]
                if not any(outer_link(chain, (left_fold, right_fold)) for chain in chains):
                    failures['apex'] = chains
            else:
                # A nontriangular panel has distinct outer spoke endpoints.
                for name, chains, fold in (
                    ('left', [(a, word[-1]) for a in left_labels], left_fold),
                    ('right', [(word[2], b) for b in right_labels], right_fold),
                ):
                    if not any(outer_link(chain, (fold,)) for chain in chains):
                        failures[name] = chains
            if not failures:
                break
            failed_words.append({'word': word, 'failed_chains': failures})
        else:
            blocked.append({'seed_edge_index': i, 'left_flank_labels': left_labels,
                            'right_flank_labels': right_labels, 'failed_words': failed_words})
    return blocked
