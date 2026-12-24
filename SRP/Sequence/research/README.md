# Checks for the SRP classification

Run the checks from the directory containing the four Sequence commands.
Use the [Sequence environment](../README.md) with the matching FLINT
headers. Install the [paper requirements](../requirements-paper.txt)
in that environment to include Shapely for the catalogue checks.

```sh
python -m pip install --only-binary :all: -r requirements-paper.txt
```

Some proofs use Python assertions. Omit `-O` and leave
`PYTHONOPTIMIZE` unset.

## Sections 2 and 3

```sh
python -B research/srp_icosahedron_check.py
python -B research/srp_large_faces_check.py
```

The first command checks ten pairwise incongruent, infinitesimally rigid
icosahedral frameworks using rational arithmetic and reduction modulo 11.
Self-intersections are allowed. The second checks 314,302 intervals in
the local collar calculations for base sizes 12 through 29. It uses Arb
and up to six workers. Neither check requires the Atlas.

## Sections 9 through 11

Each command verifies the SHA-256 digest of the
[Atlas](../output/atlas-1.62/SRP%20Atlas.html) against
[summary.json](../output/atlas-1.62/summary.json) before reading its face
lists or certified unit-edge tables. The scripts use the [Sequence](../srp/)
and [Atlas](../atlas/) modules. They assume the classification.

```sh
python -B research/srp_catalogue_check.py
python -B research/srp_plan_checks.py
python -B research/srp_symmetry.py
python -B research/srp_distance_fields/verify.py --csv degrees-recomputed.csv
python -B research/srp_signature/check.py --workers 3 --output signatures-recomputed.csv
python -B research/srp_four_dimensions/check_4_23.py
python -B research/srp_four_dimensions/check_other_three.py
python -B research/srp_four_dimensions/check_5_84.py
```

| Check | Expected result |
| --- | --- |
| [Catalogue](srp_catalogue_check.py) | 335 maps, 1,428 proper classes and 1,176 classes up to reflection. Mirror and convexity checks use certified coordinates. The numerical cut search gives 2,713 cuts and 220 elementary classes up to reflection. |
| [Multiplicity and variance](srp_plan_checks.py) | A unique variance maximum up to reflection among the SRPs of each map. Five maps have no weakly convex member. |
| [Symmetry](srp_symmetry.py) | Among the 252 mirror pairs, 195 have trivial symmetry. |
| [Squared-distance fields](srp_distance_fields/README.md) | 1,176 degrees, one per full class. The driver runs all six supporting modules. |
| [Signature](srp_signature/README.md) | 1,446 signatures including the 18 sampled prisms and antiprisms. Every nullity is three. |
| [Four-dimensional maxima](srp_four_dimensions/README.md) | On the five exceptional maps the unrestricted maximum is attained in dimension four. |

The explicit `--output` path preserves the supplied signature table.
Compare both generated files with the reference data.

```sh
cmp degrees-recomputed.csv research/srp_distance_fields/degrees.csv
cmp signatures-recomputed.csv research/srp_signature/signatures.csv
```
