# Programs cited in the paper

This index follows *The classification of star-shaped polyhedra with regular faces* by Serge Ferleger.
It covers 48 distinct project files named in the text and one additional check identified in a source comment.
The [machine-readable index](paper-scripts.csv) gives each path relative to the repository root.
A file can occur in several sections. The linked Python modules and C++ kernels are invoked by the stage drivers.

Section 1 cites the [plantri guide](https://users.cecs.anu.edu.au/~bdm/plantri/plantri-guide.txt) for comparison with unrestricted graph enumeration. The external program is independent of Sequence and is not required or redistributed here.

## 2. Maps and their realizations

The source comment identifies this independent rank check.

| In the paper | Repository file |
|---|---|
| `srp_icosahedron_check.py` | [research/srp_icosahedron_check.py](research/srp_icosahedron_check.py) |

## 3. The infinite families and the size of a face

| In the paper | Repository file |
|---|---|
| `srp_large_faces_check.py` | [research/srp_large_faces_check.py](research/srp_large_faces_check.py) |

## 4. Census

| In the paper | Repository file |
|---|---|
| `census all` | [software/census-2.0/census](software/census-2.0/census) |
| `marked/run.py` | [software/census-2.0/marked/run.py](software/census-2.0/marked/run.py) |
| `disk/run.py` | [software/census-2.0/disk/run.py](software/census-2.0/disk/run.py) |
| `prove.py` | [software/census-2.0/marked/geometry/prove.py](software/census-2.0/marked/geometry/prove.py) |
| `remark.py` | [software/census-2.0/marked/geometry/remark.py](software/census-2.0/marked/geometry/remark.py) |
| `marked/ambient.py` | [software/census-2.0/marked/ambient.py](software/census-2.0/marked/ambient.py) |
| `disk/disks.cpp` | [software/census-2.0/disk/disks.cpp](software/census-2.0/disk/disks.cpp) |

## 5. Filter

| In the paper | Repository file |
|---|---|
| `filter` | [software/filter-2.1/filter](software/filter-2.1/filter) |
| `filter-all` | [software/sequence-1.1/filter-all](software/sequence-1.1/filter-all) |
| `standard.py` | [software/filter-2.1/standard.py](software/filter-2.1/standard.py) |
| `emptiness.py` | [software/filter-2.1/emptiness.py](software/filter-2.1/emptiness.py) |
| `deeper.py` | [software/filter-2.1/deeper.py](software/filter-2.1/deeper.py) |

## 6. Universal Swift

| In the paper | Repository file |
|---|---|
| `universal-swift` | [software/universal-swift/universal-swift](software/universal-swift/universal-swift) |
| `hinges.py` | [software/universal-swift/hinges.py](software/universal-swift/hinges.py) |
| `dispatch.py` | [software/universal-swift/dispatch.py](software/universal-swift/dispatch.py) |
| `solve_zero.py` | [software/swift-zero-experimental/solve_zero.py](software/swift-zero-experimental/solve_zero.py) |
| `walk_one.py` | [software/swift-one-experimental/interval/walk_one.py](software/swift-one-experimental/interval/walk_one.py) |
| `hinge.cpp` | [software/swift-two-experimental/hinge.cpp](software/swift-two-experimental/hinge.cpp) |
| `signed_one.py` | [software/universal-swift/signed_one.py](software/universal-swift/signed_one.py) |
| `hinge_solver.py` | [software/swift-two-experimental/hinge_solver.py](software/swift-two-experimental/hinge_solver.py) |
| `solve_three.py` | [software/swift-three-experimental/solve_three.py](software/swift-three-experimental/solve_three.py) |

## 7. Existence and exhaustion

The replay command is the same driver as in Section 6, with the option `--replay`.

| In the paper | Repository file |
|---|---|
| `hinge_positive.py` | [software/swift-two-experimental/hinge_positive.py](software/swift-two-experimental/hinge_positive.py) |
| `universal-swift` | [software/universal-swift/universal-swift](software/universal-swift/universal-swift) |

## 8. Algebraic coordinates

| In the paper | Repository file |
|---|---|
| `boxes.py` | [software/swift-coordinates/boxes.py](software/swift-coordinates/boxes.py) |
| `coordinate_frames.py` | [software/srp-coordinates/coordinate_frames.py](software/srp-coordinates/coordinate_frames.py) |
| `shared_constants.py` | [software/srp-coordinates/shared_constants.py](software/srp-coordinates/shared_constants.py) |
| `rings.py` | [software/swift-coordinates/rings.py](software/swift-coordinates/rings.py) |
| `audit.py` | [software/swift-coordinates/audit.py](software/swift-coordinates/audit.py) |
| `swift-coordinates` | [software/swift-coordinates/swift-coordinates](software/swift-coordinates/swift-coordinates) |
| `volumes_run.py` | [software/atlas-1.62/volumes_run.py](software/atlas-1.62/volumes_run.py) |

## 9. The catalogue

| In the paper | Repository file |
|---|---|
| `atlas_mirrors.py` | [software/srp-coordinates/atlas_mirrors.py](software/srp-coordinates/atlas_mirrors.py) |
| `srp_catalogue_check.py` | [research/srp_catalogue_check.py](research/srp_catalogue_check.py) |
| `srp_cuts.py` | [software/srp-coordinates/srp_cuts.py](software/srp-coordinates/srp_cuts.py) |
| `cap_tilings.py` | [software/srp-coordinates/cap_tilings.py](software/srp-coordinates/cap_tilings.py) |
| `srp_piece_match.py` | [software/srp-coordinates/srp_piece_match.py](software/srp-coordinates/srp_piece_match.py) |

## 10. Preliminary observations

| In the paper | Repository file |
|---|---|
| `srp_plan_checks.py` | [research/srp_plan_checks.py](research/srp_plan_checks.py) |
| `srp_symmetry.py` | [research/srp_symmetry.py](research/srp_symmetry.py) |
| `srp_distance_fields/verify.py` | [research/srp_distance_fields/verify.py](research/srp_distance_fields/verify.py) |
| `ordinary.py` | [research/srp_distance_fields/ordinary.py](research/srp_distance_fields/ordinary.py) |
| `radicals.py` | [research/srp_distance_fields/radicals.py](research/srp_distance_fields/radicals.py) |
| `eleven.py` | [research/srp_distance_fields/eleven.py](research/srp_distance_fields/eleven.py) |
| `check69.py` | [research/srp_distance_fields/check69.py](research/srp_distance_fields/check69.py) |
| `check64.py` | [research/srp_distance_fields/check64.py](research/srp_distance_fields/check64.py) |
| `check46.py` | [research/srp_distance_fields/check46.py](research/srp_distance_fields/check46.py) |

## 11. Variance and rigidity

| In the paper | Repository file |
|---|---|
| `srp_signature/check.py` | [research/srp_signature/check.py](research/srp_signature/check.py) |
| `srp_plan_checks.py` | [research/srp_plan_checks.py](research/srp_plan_checks.py) |
| `check_4_23.py` | [research/srp_four_dimensions/check_4_23.py](research/srp_four_dimensions/check_4_23.py) |
| `check_other_three.py` | [research/srp_four_dimensions/check_other_three.py](research/srp_four_dimensions/check_other_three.py) |
| `check_5_84.py` | [research/srp_four_dimensions/check_5_84.py](research/srp_four_dimensions/check_5_84.py) |

## Verification

The reference LaTeX source has SHA-256 `1100f4bf91a1b4cd00c0d6fa4b1e933d85043aceb9262a6a415e3ee1e3a5cc42`. The draft is separate from this software deposit. To check a local copy, run

~~~sh
python3 -B tools/check_sources.py --paper /path/to/srp_classification.tex
~~~
