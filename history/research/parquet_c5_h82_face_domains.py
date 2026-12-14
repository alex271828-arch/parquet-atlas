"""Display the surviving H82 first-layer domains in their recorded local frames.

Run from any directory. Redirect stdout to save the list.
"""
import csv
import sys
from pathlib import Path


OUT = Path(__file__).resolve().parents[1] / 'output'
LABELS = ('T', 'A', 'Z+', 'Z-')


def label(slot, digit):
    mask = int(digit, 16)
    if slot == 'T':
        if mask != 1:
            raise ValueError('unexpected triangle domain')
        return 'T'
    if slot != 'Q' or not mask or mask & 1:
        raise ValueError('unexpected quadrilateral domain')
    words = [w for i, w in enumerate(LABELS) if mask & (1 << i)]
    return words[0] if len(words) == 1 else 'Q[' + ','.join(words) + ']'


def main():
    with (OUT / 'parquet-c5-h82-next-z-words.csv').open() as source:
        rows = {r['cyclic_triples']: r for r in csv.DictReader(source)}
    with (OUT / 'parquet-c5-h82-second-layer.csv').open() as source:
        survivors = [r['cyclic_triples'] for r in csv.DictReader(source)
                     if int(r['common_face_words_on_rim'])]
    print('H82 | First-layer face domains after propagation from neighboring Z faces')
    print('Each triple lists the outgoing edge panel, incoming wedge, outgoing wedge.')
    print('Words in the stored local frame: T = 333, A = 3636, Z+ = 3366, Z- = 3663.')
    print('3 = 60 degrees, 6 = 120 degrees. Q[...] lists the remaining alternatives.')
    print('Domains are per face. Constraints between different faces still apply.\n')
    fixed = 0
    for shape in survivors:
        row = rows[shape]
        assert int(row['compatible_first_layer_with_lengths_and_tips'])
        slots = shape.replace(' ', '')
        assert len(slots) == len(row['domains']) == 15
        faces = [label(s, d) for s, d in zip(slots, row['domains'])]
        triples = [' '.join(faces[i:i+3]) for i in range(0, 15, 3)]
        fixed += all(not w.startswith('Q[') for w in faces)
        print(f'{shape}    {" / ".join(triples)}')
    print(f'{len(survivors)} shapes, {fixed} with all domains singletons.', file=sys.stderr)


if __name__ == '__main__':
    main()
