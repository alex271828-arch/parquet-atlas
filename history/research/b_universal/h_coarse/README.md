# Erasing fan edges to reach the five words

This experiment starts with the **recorded** 370 angular bases with largest
label at most six and at least one B or H face. It tests a proposed
reduction. It cannot prove completeness of the input catalogue.

Run from the project root in the [pass Z environment](../../z_universal/strict/growth/sources/README.md).

```sh
python3.10 -B research/b_universal/h_coarse/erase.py
```

## Test

At each old face normal keep a subset of incident spherical edges.
Between two retained edges sum the old turns, measured in sixtieths
of a full revolution. Allow precisely three outcomes.

* No retained edges. The normal disappears.
* Two opposite edges, with both turns equal to 30. Suppress the straight point.
* A five-word face. Its new turns spell T, R, P, A or Z.

A single edge must have the same status at both ends. Propagate forced
statuses, branch on a face with the fewest choices and try every remaining
mask. Keep at least four area faces. In primal notation identify the
endpoints of the deleted edges. Canonicalize each quotient up to reflection.
Test positive side lengths by the project’s exact closure test and compare
full map codes with the 6,202 pass Z types and their 123 no-Z boundary types.

Repeat after restoring **one** wheel at each possible 33333 site. A
33333 label alone does not assert regularity. To witness a restoration
use a certified ordinary core whose fused fan reduces to the given
base. Retain just one actual pentagonal wheel in this reduction,
suppress the rectangular bevels, and check the full resulting map against
the proposed restoration. The comparison is up to map symmetry.
There are 627 witnessed pairs among 636 distinct (base, restored map)
pairs. Unwitnessed restorations yield 34 additional maps with positive
lengths outside the five-word catalogue. They are omitted from the
conclusions below. For every direct or witnessed trial the positive-length
test and catalogue membership agree.

## Recorded results

Each entry counts input bases admitting at least one choice. The last two
columns allow either direct erasure or one witnessed restoration first.

| Source | Bases | Direct angular | Direct in catalogue | Either in catalogue | Either keeping all P |
|---|---:|---:|---:|---:|---:|
| H only | 22 | 18 | 17 | 18 | 18 |
| B only | 327 | 322 | 319 | 322 | 322 |
| Both | 21 | 19 | 19 | 19 | 18 |
| Union | 370 | 359 | 355 | 359 | 358 |

The 355 direct successes use 254 distinct catalogue parents. Allowing
one witnessed wheel gives 388 distinct catalogue parents. The four
newly covered bases have fingerprints beginning 146567b6, 750acd1b,
b70103e8 and 658b1a5e. One base, b60659ef, requires losing a P.
Eleven bases admit no direct erasure and no one-wheel repair.

## Output

In [the output folder](../../../output/b-universal/h-coarse) the files are

* `summary.json` with entries [number of bases, number of distinct parents].
  Use `either_witnessed` for the union of direct and witnessed one-wheel
  families. `wheel` and `either` include the unwitnessed trials for audit.
* `parents.json.gz` with all candidate parents as canonical dart maps, including
  failed length tests.
* `witnesses.json.gz` with one record per base. The fields `direct` and
  `one_wheel` give the direct search and a list of single-wheel searches.
  A non-null `tip` is a vertex representative dart in the base.
  `source` fingerprints the canonical map used for erasure. For restorations
  the field `certificate` gives a certified core fingerprint and a tip dart
  in the map obtained by fusing that core and removing the wheels, before
  suppressing bevels. A null restoration certificate means no witness found.
  The `trials` count precedes deduplication. Each distinct parent has one
  `erase` list of smaller twin-dart indices in the source. `keep_P` preserves
  every pentagon in that source, including a restored P. `lengths` records
  positive closure, `in_Z` records membership including the no-Z boundary.
  All fingerprint fields use the project's `wheels.fingerprint`.

Inputs are `output/b-universal/bases.json.gz`, `output/b-universal/small/certified.json.gz`,
and the `boundary/no-z.jsonl` and `generation/types.jsonl` files under
`output/z-universal/strict/terminal-growth/sources`.
