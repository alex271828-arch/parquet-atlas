# The five-word census

[Proof](../../output/pdf/angular-complete.pdf) · [AMS-LaTeX](angular-complete.tex) · [Generator](angular_complete.py) · [Coverage](../../output/z-universal/angular-complete/search/coverage.json) · [Original 52 roots](../../output/z-universal/angular-complete/original-52.tsv) · [Families](../../output/z-universal/angular-complete/base-families.tsv) · [Ancestry](../../output/z-universal/angular-complete/ancestry.tsv)

Use maximal faces T = 333, R = 4444, P = 55555, A = 3636 and Z = 3366. Every level identifies reflection. All lengths are free subject to the angle words and common edge constraints. No previously enumerated PP, ordinary core or angular base is an input.

| Condition on the finished type | Bases | Ordinary cores | Types |
|---|---:|---:|---:|
| All five words | 410 | 1,169 | 6,325 |
| Outside standard families | 405 | 1,163 | 6,319 |
| Contains Z | 364 | 1,079 | 6,202 |
| Contains no Z | 103 | 123 | 123 |
| Shared by the last two rows | 57 | 33 | 0 |
| Nonstandard without Z | 97 | 117 | 117 |
| Shared by Z and nonstandard types without Z | 56 | 33 | 0 |

The standard types here are the prisms and antiprisms on three, four and five sides. Removing them deletes only five bases because the octahedral base still contributes another type. The icosahedral base has 82 cores and 576 descendants, of which 570 contain Z. The filenames in `finite/` give sorted subsets. The zero-based indices in the family tables always refer to the full lists.

## Charge and the rectangle test

Write δ for the vertex defect in degrees and j for the number of pentagon corners. The program's charge is h = (δ − 12j)/30. The residual charge q equals h except at an apex 33333, where q = h − 2 = 0. One pentagon accounts for 60° of the 720° total, as does one apex. Thus the residual sum is 2d with d = 12 − p − u. In the table remaining after the first 4,436 roots every vertex with positive residual charge lies on a rectangle. This need not hold for the full alphabet. For the last rectangle root each rectangle contributes four units, giving d = 2r.

## Reproduction

Use Python 3.10 with assertions, a C++20 compiler and the [project dependencies](strict/growth/sources/README.md). From the project root run

```sh
python3.10 -B research/z_universal/angular_complete.py --workers 8 --equality --strip --symmetry
```

A fresh traversal has no node or time limit. The output defaults to `output/z-universal/angular-fresh-complete`. For a shorter audit, copy the saved output to a clean temporary directory. The replay rebuilds the collars, checks job scopes and output counts, decodes every emitted map, verifies the screening decisions and repeats development. Only a fresh traversal repeats every rejected search branch.

```sh
audit=$(mktemp -d)
cp -R output/z-universal/angular-complete "$audit/result"
python3.10 -B research/z_universal/angular_complete.py --replay --out "$audit/result" --work "$audit/worker" --workers 8
```

## Coverage

1. [Generate](angular_build.py) the marked stars, collars and shared fold intervals from the angle words. The 4,862 collars are search roots. [The ordering file](angular_order.txt) gives priority to 4,436 indices chosen for speed. Its complement is computed from all the generated indices and the combined list is checked to be a permutation. The remaining roots have priority R, Z, A, P, T. A completion has a least collar, and the worker forbids only earlier collars while searching that root.
2. Pair one free half-edge to another or supply its other endpoint with an entire new vertex star. Propagate the face words, link bounds, angular defect and corrected length equations from the [five-word reduction](../b_universal/five/five.tex). At the last R root the [tie breaker](angular_square.py) takes the least reading of the four neighboring collars over all rectangles and both orientations.
3. The shortcut `--equality` invokes the [3356 exclusion](no_h/README.md) only on the rectangle-free suffix with Z. The residual charge there is zero. The shortcut `--strip` uses the [isolated rectangle lemma](strict/rectangles/README.md) only at the last rectangle collar with Z. Every such rectangle costs four residual units. The two applications and the transfer to angular bases are proved in the note. Each shortcut can be omitted to expand the search. The timing of the fully unrestricted search is unknown.
4. [Screen](angular_sieve.py) the canonical maps. Verify interval exclusions, flat fan certificates and [simultaneous support](angular_support.py). For an unrecognized pure T,R,P map, certify another convex realization of its intrinsic unit metric by [diagonal flips and interval Newton inclusion](angular_unit.py). Its extra maximal edges contradict Alexandrov uniqueness. The geometric certificates replace any use of the regular-faced catalogue for rejection.
5. [Develop](angular_lift.py) the successful bases by reversing bevels, pair reductions and wheels. Test the resulting cores and open all admissible sets of 3535 contacts. A positive solution of the joint length equations is required, and each output contracts back to its recorded parent. [Final grouping](angular_summary.py) classifies the finished types. The original root numbers and the [old census](../../output/z-universal/angular-complete/five-comparison.json) enter only the following optional comparisons.

```sh
python3.10 -B research/z_universal/angular_origins.py output/z-universal/angular-fresh-complete output/z-universal/angular-independent
python3.10 -B research/z_universal/angular_compare.py output/z-universal/angular-fresh-complete --workers 8
```

The [earlier bounded experiment](angular_bases.py) left 52 of the original ordered trees unfinished. The new partition covers their union along with the other roots. It keeps none of the incomplete logs as negative evidence. Regrouping the answer by the original least collar locates 44 bases, 322 cores and 1,900 types under those 52 indices. The 1,890 types in this group containing Z all belong to the previously recorded catalogue.
