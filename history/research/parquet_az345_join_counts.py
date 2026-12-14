"""Count whole-rim alignments from the weight and vertex shelves printed by join-library."""
import argparse
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vertices', type=int)
    args = parser.parse_args()
    shelves = {}
    weights = set()
    for line in sys.stdin:
        if not line.startswith('weight='):
            continue
        fields = dict(token.split('=', 1) for token in line.split())
        weight = int(fields['weight'])
        if weight in weights:
            parser.error('duplicate weight in catalogue')
        weights.add(weight)
        for key, val in fields.items():
            if key.startswith('n') and key[1:].isdigit():
                shelves[weight, int(key[1:])] = int(val)
    v = args.vertices
    if v < 4 or not set(range(1, v)) <= weights:
        parser.error('generate weights 1 through V-1 using a vertex bound of at least V')
    if (v - 2, v) not in shelves:
        parser.error('catalogue has no outer disk of size V; check the vertex bound')

    print('rim disks_left disks_right unordered_pairs fixed_orientation_shifts both_orientations')
    pairs = shifts = 0
    for rim in range(3, v + 1):
        left = (v + rim) // 2
        right = v + rim - left
        a = shelves.get((2*left - rim - 2, left), 0)
        b = shelves.get((2*right - rim - 2, right), 0)
        count = a*(a + 1)//2 if left == right else a*b
        pairs += count
        shifts += count*rim
        print(rim, a, b, count, count*rim, 2*count*rim)
    print(f'total pairs={pairs} fixed_orientation_shifts={shifts} both_orientations={2*shifts}')


if __name__ == '__main__':
    main()
