"""Degree-five first-rim obstruction for W=(3,12,12,6,6,12,12)."""
import json

from parquet_face_domains import canonical_face, get_catalogue
from parquet_symmetric_hexagon_fives import FACE as S, RETIRED as BEFORE_S, certify_window


FACE = (3, 12, 12, 6, 6, 12, 12)
RETIRED = BEFORE_S | {canonical_face(S)}


def certify():
    result = certify_window(FACE, get_catalogue(RETIRED))
    assert result['local_cases_by_number_of_free_arms'] == {0: 212, 1: 44, 2: 5}
    return result


if __name__ == '__main__':
    print(json.dumps(certify(), indent=2))
