"""Reproduce the (3,5,3) layer census for the face (6,12^10)."""

import json

from parquet_eleven_layers import assignment_counts, census as layer_census


def census():
    return layer_census(5)


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
