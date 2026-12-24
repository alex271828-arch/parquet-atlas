# Programs cited in the paper

Each link opens the implementation used in Sequence 1.2. The [CSV index](paper-scripts.csv) lists each name once per section, with paths relative to this directory.

## 2. Maps and their realizations

| Program or command | Role |
| --- | --- |
| [`srp_icosahedron_check.py`](research/srp_icosahedron_check.py) | Checks the unit edges and the rank of the pinned rigidity matrix modulo 11 for the icosahedral examples. |

## 3. The infinite families and the size of a face

| Program or command | Role |
| --- | --- |
| [`srp_large_faces_check.py`](research/srp_large_faces_check.py) | Checks the local collar configurations for face sizes 12 through 29 by interval arithmetic. |

## 4. Census

| Program or command | Role |
| --- | --- |
| [`census all`](census) | Runs the nine passes in proof order. |
| [`marked.py`](srp/census/marked.py) | Covers the folds at a marked polygon of size 11, 9 or 7 and checks the odd face exclusions in passes 10 and 8. |
| [`heptagon.py`](srp/census/heptagon.py) | Changes the marked heptagon to rule out the remaining collar pattern. |
| [`disk.py`](srp/census/disk.py) | Enumerates collars, applies geometric tests and schedules the surviving disk searches. |
| [`disks.cpp`](srp/census/disks.cpp) | Grows the dual fragments, exhausts the possible fillings and labels the resulting maps canonically. |

## 5. Filter

| Program or command | Role |
| --- | --- |
| [`filter`](filter) | Filters a single Census pass. |
| [`filter all`](filter) | Filters all nine Census passes. |
| [`filter.py`](srp/filter/filter.py) | Applies F, FE and FDE in order and records the first conclusive exclusion for each rejected map. |

## 6. Universal Swift

| Program or command | Role |
| --- | --- |
| [`universal-swift`](universal-swift) | Computes an exhaustive decision for each surviving map or reports that a case remains open. |
| [`hinges.py`](srp/swift/hinges.py) | Finds the minimum number of hinge seeds and a marking that attains it. |
| [`swift.py`](srp/swift/swift.py) | Selects the search using the seed count, largest face size and vertex count. Checks and records the outcome. |
| [`zero.py`](srp/swift/zero.py) | Enumerates the folds with no free hinge and reconstructs surviving placements exactly. |
| [`angle.py`](srp/swift/angle.py) | Constructs one-parameter walks using distances and sphere intersections. |
| [`walk.cpp`](srp/swift/walk.cpp) | Subdivides both semicircle charts and tests all continuations of the walk. |
| [`signed_plan.py`](srp/swift/signed_plan.py) | Chooses the seeds and the propagation order for the signed search. |
| [`signed.py`](srp/swift/signed.py) | Runs the signed search with one, two or three seeds and checks coverage of its search tree. |
| [`hinge.cpp`](srp/swift/hinge.cpp) | Propagates the signed fold constraints and subdivides the remaining intervals. |

## 7. Existence and exhaustion

| Program or command | Role |
| --- | --- |
| [`terminals.py`](srp/swift/terminals.py) | Accounts for every terminal box of the signed search. |
| [`isolation.py`](srp/swift/isolation.py) | Isolates roots and checks local uniqueness for labelled placements. |
| [`geometry.py`](srp/swift/geometry.py) | Checks geometric admissibility and identifies placements up to proper isometry and relabelling. |
| [`universal-swift`](universal-swift) | Recomputes a decision and compares its certificate and realizations with the stored record. |

## 8. Algebraic coordinates

| Program or command | Role |
| --- | --- |
| [`boxes.py`](srp/coordinates/boxes.py) | Eliminates linear constraints and reconstructs algebraic parameters from isolating boxes. |
| [`frames.py`](srp/coordinates/frames.py) | Ranks coordinate frames and handles regular rings. |
| [`constants.py`](srp/coordinates/constants.py) | Finds shared algebraic constants and simplifies the vertex formulas. |
| [`audit.py`](srp/coordinates/audit.py) | Checks unit edges, labelled distances and orientation against Swift with 384-bit intervals. |
| [`swift-coordinates`](swift-coordinates) | Generates and verifies the unit-edge coordinate tables. |
| [`volumes_run.py`](atlas/volumes_run.py) | Expresses each volume in the coordinate constants and computes a decimal approximation. |

## 9. The catalogue

| Program or command | Role |
| --- | --- |
| [`atlas_mirrors.py`](atlas/atlas_mirrors.py) | Proposes a mirror partner for each realization. |
| [`srp_catalogue_check.py`](research/srp_catalogue_check.py) | Checks mirror assignments and convexity, and reproduces the numerical cut counts. |
| [`srp_cuts.py`](atlas/srp_cuts.py) | Searches for cuts along planar cycles of edges. |
| [`cap_tilings.py`](atlas/cap_tilings.py) | Tests whether the interface admits a tiling by unit-edge regular polygons. |
| [`srp_piece_match.py`](atlas/srp_piece_match.py) | Identifies both pieces of a cut in the Atlas. |

## 10. Preliminary observations

| Program or command | Role |
| --- | --- |
| [`srp_plan_checks.py`](research/srp_plan_checks.py) | Counts realizations of each map under proper and full congruence. |
| [`srp_symmetry.py`](research/srp_symmetry.py) | Tests which map automorphisms preserve all squared distances. |
| [`srp_distance_fields/verify.py`](research/srp_distance_fields/verify.py) | Recomputes the squared-distance field degrees for all 1,176 finite classes up to reflection. |
| [`ordinary.py`](research/srp_distance_fields/ordinary.py) | Computes degrees by rational row reduction in a power basis. |
| [`radicals.py`](research/srp_distance_fields/radicals.py) | Checks independence of products of square roots over a smaller field. |
| [`eleven.py`](research/srp_distance_fields/eleven.py) | Computes the distance fields of the pass 11 realizations in a common degree-ten field. |
| [`check69.py`](research/srp_distance_fields/check69.py) | Verifies the two jointly isolated entries of `4.[69]`. |
| [`check64.py`](research/srp_distance_fields/check64.py) | Verifies the squared-distance field and the degree of the length AK for `4.[64].2`. |
| [`check46.py`](research/srp_distance_fields/check46.py) | Verifies the four jointly isolated entries of `4.[46]`. |

## 11. Variance and rigidity

| Program or command | Role |
| --- | --- |
| [`srp_signature/check.py`](research/srp_signature/check.py) | Computes the inertia of the operator T from the certified coordinates. |
| [`srp_plan_checks.py`](research/srp_plan_checks.py) | Groups weakly convex realizations by map and compares vertex variances. |
| [`check_4_23.py`](research/srp_four_dimensions/check_4_23.py) | Certifies the four-dimensional variance maximum for `4.[23]`. |
| [`check_other_three.py`](research/srp_four_dimensions/check_other_three.py) | Certifies the maxima for `5.[46]`, `5.[66]` and `5.[81]`. |
| [`check_5_84.py`](research/srp_four_dimensions/check_5_84.py) | Verifies the maximum for `5.[84]` by exact arithmetic over the field generated by the fourth root of five. |
