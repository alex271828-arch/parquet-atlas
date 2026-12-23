# Checks for the SRP classification

Run these commands from the repository root with the Sequence Python
environment active. Leave assertions enabled. Some checks use Python
`assert`, so omit `-O` and leave `PYTHONOPTIMIZE` unset.

## Sections 2 and 3

```sh
python -B research/srp_icosahedron_check.py
python -B research/srp_large_faces_check.py
```

The first command uses rational arithmetic and reduction modulo 11 to
check ten distinct infinitesimally rigid frameworks. It allows
self-intersections. The second checks the local collar calculations for
base sizes 12 through 29 with Arb intervals. It uses up to six workers.
Neither check requires the Atlas.

## Sections 9 through 11

These scripts read the unit-edge tables embedded in the
[Atlas](../output/atlas-1.62/SRP%20Atlas.html) after checking its SHA-256
digest against [summary.json](../output/atlas-1.62/summary.json). They
assume the classification and the certified coordinates. They use the
bundled Python modules in [software](../software/) and the packages
python-flint, SymPy, NumPy, SciPy and Shapely.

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
| [Catalogue](srp_catalogue_check.py) | 335 maps, 1,428 proper classes and 1,176 classes up to reflection. Mirror and convexity checks use certified coordinates. The cuts and elementary counts are numerical. |
| [Multiplicity and variance](srp_plan_checks.py) | A unique variance maximum up to reflection among the SRPs of each map. Five maps have no weakly convex member. |
| [Symmetry](srp_symmetry.py) | Among the 252 mirror pairs, 195 have trivial symmetry. |
| [Squared-distance fields](srp_distance_fields/README.md) | 1,176 degrees, one per full class. The driver runs all six supporting modules. |
| [Signature](srp_signature/README.md) | 1,446 signatures including the 18 sampled prisms and antiprisms. Every nullity is three. |
| [Four-dimensional maxima](srp_four_dimensions/README.md) | On the five exceptional maps the unrestricted maximum is attained in dimension four. |

The two explicit output paths above preserve both reference tables.
Compare the newly generated files with the supplied data by running

```sh
cmp degrees-recomputed.csv research/srp_distance_fields/degrees.csv
cmp signatures-recomputed.csv research/srp_signature/signatures.csv
```
