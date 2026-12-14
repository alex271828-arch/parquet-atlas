"""Optional regression against saved pass Z types. This is separate from the proof."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json


def check(faces):
    sides = defaultdict(dict)
    for i, (vs, angles) in enumerate(faces):
        pairs = list(zip(angles, angles[1:] + angles[:1]))
        is_z = sorted(angles) == [3, 3, 6, 6] and (6, 6) in pairs
        for a, b, pair in zip(vs, vs[1:] + vs[:1], pairs):
            role = "R" if angles == [4] * 4 else "keep"
            if is_z:
                role = {12: "short", 9: "leg", 6: "keep"}[sum(pair)]
            sides[tuple(sorted((a, b)))][i] = role
    collapse_legs = {}
    for neighbors in sides.values():
        assert len(neighbors) == 2
        for i, role in neighbors.items():
            if role == "short":
                (other,) = set(neighbors) - {i}
                collapse_legs[i] = neighbors[other] not in {"short", "leg"}
    used = set()
    for edge, neighbors in sides.items():
        votes = set()
        for i, role in neighbors.items():
            if role == "R":
                zero = all(x == "R" for x in neighbors.values())
            elif role == "leg":
                zero = collapse_legs[i]
            elif role == "short":
                zero = not collapse_legs[i]
            else:
                zero = False
            votes.add(zero)
        assert len(votes) == 1
        if votes.pop():
            assert used.isdisjoint(edge)
            used.update(edge)
    for i, (vs, angles) in enumerate(faces):
        if angles == [4] * 4:
            common = [
                all(x == "R" for x in sides[tuple(sorted((a, b)))].values())
                for a, b in zip(vs, vs[1:] + vs[:1])
            ]
            assert common in ([True, False] * 2, [False, True] * 2)
    return any(collapse_legs.values())


if __name__ == "__main__":
    data = (
        Path(__file__).resolve().parents[4]
        / "output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz"
    )
    with gzip.open(data) as f:
        types = json.load(f)["types"]
    counts = Counter()
    for model in types.values():
        faces = model["faces"]
        p = sum(len(vs) == 5 for vs, _ in faces)
        if p in (11, 12):
            has_legs = check(faces)
            counts[p, has_legs] += 1
    for key in sorted(counts):
        print(key[0], "pentagons,", "some legs" if key[1] else "short bases only", counts[key])
    print(sum(counts.values()), "maps passed edge agreement and matching.")
