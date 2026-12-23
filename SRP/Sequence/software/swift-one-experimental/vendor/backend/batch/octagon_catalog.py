"""Bind O1 through O472 to the original order and labels of the octagon survivor list."""
import hashlib
import json
from pathlib import Path


ENGINE = Path(__file__).resolve().parents[1]
SOURCE = ENGINE.parent / 'srp-8-gon/filtering/remaining-face-lists.jsonl'
SOURCE_SHA256 = 'fc0bec40306beccf70007c8e8547eaad92968cffddd7509b295da573b4c29786'
CASES = tuple(f'O{i}' for i in range(1, 473))
INDEX = 'octagon-index.json'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def index_records(lines):
    """Validate both the source stream and each Census identifier before assigning numbers."""
    if len(lines) != len(CASES) or digest(b''.join(lines)) != SOURCE_SHA256:
        raise ValueError('Different ordered octagon candidate list')
    records = []
    seen = set()
    for case, line in zip(CASES, lines):
        row = json.loads(line)
        faces = row['faces']
        canonical_code = repr((-1, tuple(map(tuple, faces)))).encode()
        candidate_id = row['candidate_id']
        if (candidate_id in seen or digest(canonical_code) != candidate_id
                or not any(len(face) == 8 for face in faces)):
            raise ValueError(f'Invalid octagon candidate record for {case}')
        seen.add(candidate_id)
        records.append(dict(case=case, candidate_id=candidate_id, input_sha256=digest(line)))
    return dict(source='srp-8-gon/filtering/remaining-face-lists.jsonl', source_sha256=SOURCE_SHA256,
                count=len(records), records=records)


def verify(examples):
    lines = [(examples / f'{case}.json').read_bytes() for case in CASES]
    index = index_records(lines)
    if index != json.loads((examples / INDEX).read_bytes()):
        raise ValueError('Octagon index differs from the packaged face lists')
    return index


def import_examples(source, examples):
    lines = source.read_bytes().splitlines(keepends=True)
    index = index_records(lines)
    examples.mkdir(exist_ok=True, parents=True)
    for case, line in zip(CASES, lines):
        (examples / f'{case}.json').write_bytes(line)
    (examples / INDEX).write_text(json.dumps(index, indent=2) + '\n')
    verify(examples)
    return index


if __name__ == '__main__':
    result = import_examples(SOURCE, ENGINE / 'examples')
    print(f"Imported {result['count']} octagon face lists in source order. SHA-256 {result['source_sha256']}")
