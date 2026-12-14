"""Emit the H82 shared-length lookup table for the native partial Gram replay."""
import sys
from itertools import product

from parquet_c5_h82_tree_lengths import comparisons, outcome, pentagon_orders


def length_table():
    orders = pentagon_orders()
    result = bytearray()
    for corners in product('=<>?', repeat=5):
        relation = comparisons(corners)
        for triangles in product((False, True), repeat=5):
            result.append(outcome(relation, triangles, orders) == 'positive shared lengths')
    return result


if __name__ == '__main__':
    sys.stdout.buffer.write(length_table())
