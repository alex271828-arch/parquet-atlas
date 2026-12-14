"""Count bridge choices for the twelve disjoint pentagon faces of a marked map."""
from collections import Counter
import gzip
import json
from pathlib import Path
from zipfile import ZipFile


def spanning_trees(edges, sites):
    """Evaluate a Laplacian cofactor by fraction-free elimination."""
    laplacian = [[0] * sites for _ in range(sites)]
    for (a, b), weight in edges.items():
        laplacian[a][a] += weight
        laplacian[b][b] += weight
        laplacian[a][b] -= weight
        laplacian[b][a] -= weight
    matrix = [row[:-1] for row in laplacian[:-1]]
    previous = 1
    for k in range(len(matrix) - 1):
        pivot = matrix[k][k]
        assert pivot > 0  # Cofactor of a connected graph is positive definite.
        for i in range(k + 1, len(matrix)):
            for j in range(k + 1, len(matrix)):
                numerator = matrix[i][j]*pivot - matrix[i][k]*matrix[k][j]
                quotient, remainder = divmod(numerator, previous)
                assert remainder == 0
                matrix[i][j] = quotient
        previous = pivot
    return matrix[-1][-1]


def report(row):
    faces = [ring for ring, marks in row['faces']]
    pentagons = [ring for ring in faces if len(ring) == 5]
    owner = {v: i for i, ring in enumerate(pentagons) for v in ring}
    if len(pentagons) != 12 or len(owner) != 60:
        return
    assert set(owner) == {v for ring in faces for v in ring}
    edges = {tuple(sorted((a,b))) for ring in faces
             for a,b in zip(ring,ring[1:]+ring[:1]) if owner[a] != owner[b]}
    bundles = Counter(tuple(sorted((owner[a],owner[b]))) for a,b in edges)
    return dict(id=row['id'], faces=len(faces), bundle_sizes=dict(Counter(bundles.values())),
                unweighted_trees=spanning_trees(dict.fromkeys(bundles,1),12),
                bridge_choices=spanning_trees(bundles,12))


if __name__ == '__main__':
    package = Path(__file__).resolve().parents[1]/'output/pdf/parquet-five-face-seeds/seed-checks.zip'
    with ZipFile(package) as z, z.open('ports/pentagons.jsonl.gz') as member, gzip.open(member,'rt') as f:
        for line in f:
            result = report(json.loads(line))
            if result:
                print(json.dumps(result))
