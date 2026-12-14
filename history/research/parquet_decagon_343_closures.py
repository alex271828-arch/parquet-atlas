"""Check whole-face assignments on the (3,4,3) belt of (6,12^4)^2."""
import json

from parquet_decagon_quad_closures import census as belt_census, corner_states


BELT = corner_states(4)


def census():
    return belt_census(4)


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
