"""A labelled unit-edge map at a stage boundary.

The face list defines the candidate identifier. The input digest additionally
binds the exact Filter row (without its line terminator). Internal geometry
uses consecutive integers, with original labels stored in input_labels.
"""

import json
from dataclasses import dataclass
from hashlib import sha256


@dataclass(frozen=True)
class Map:
    case: str | None
    candidate_id: str
    input_sha256: str
    labels: tuple
    cycles: tuple

    @classmethod
    def read(cls, raw: bytes):
        data = json.loads(raw)
        if isinstance(data, list):
            data = {"faces": data}
        if (
            not isinstance(data, dict)
            or not isinstance(data.get("faces"), list)
            or not data["faces"]
        ):
            raise ValueError("A nonempty list of face cycles is required")
        for f in data["faces"]:
            if not (
                isinstance(f, list)
                and 3 <= len(f) <= 11
                and all(type(v) in (int, str) for v in f)
                and len(set(f)) == len(f)
            ):
                raise ValueError("Invalid face cycle")
        cycles = tuple(map(tuple, data["faces"]))
        key = sha256(repr((-1, cycles)).encode()).hexdigest()
        if data.get("candidate_id", key) != key:
            raise ValueError("Candidate ID disagrees with the face list")
        n = max(map(len, cycles))
        name = next(
            (data[k] for k in ("case", f"{n}FDE", f"{n}FE", f"{n}F", f"{n}C") if k in data), None
        )
        if name is not None and not isinstance(name, str):
            raise ValueError("Expected a string case name")
        labels = tuple(sorted(set().union(*cycles), key=lambda v: (type(v) is str, v)))
        return cls(name, key, sha256(raw).hexdigest(), labels, cycles)

    def dense(self):
        indices = {v: i for i, v in enumerate(self.labels)}
        return [[indices[v] for v in face] for face in self.cycles]
