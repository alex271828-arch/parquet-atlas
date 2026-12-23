# SRP Filter 2.1

Filter takes one verified Census 2.0 pass with maximum face size 3 through 11.
The three successive catalogues are nF, nFE and nFDE. Each consists of the
parent maps for which the stage found no proof of impossibility. A surviving
map can have zero, one or several star realizations. Universal Swift determines all realizations.

Use the [Sequence wrapper](../sequence-1.1/README.md) to run all nine passes.
The single-pass command below also accepts a Census run containing just the selected pass.

## Running one pass

Install the [requirements](requirements.txt) in the repository's Python environment.
Use Python 3.10 through 3.12 on Linux or macOS with a C++17 compiler supporting
signed 128-bit integers. From the repository root, test the installation with

```sh
python3 -m pip install -r software/filter-2.1/requirements.txt
./software/filter-2.1/filter --version
python3 -B -m unittest discover -s software/filter-2.1/tests -v
```

The launcher uses `SRP_FILTER_PYTHON` if set, then a `.venv` in the package,
its parent or the repository root, then the current interpreter.
Each process uses one numerical-library thread. Native kernels compile on
demand. The default worker count is the number of CPUs available to the
process. Use `--workers` to leave capacity for other jobs.

This example runs Pass 8 from a completed Census in `work/census`.
The input may also be its `pass-08` directory or that directory's
`candidates.jsonl`. Choose a new directory for each run.

```sh
n=8
src="$PWD/work/census"
dst="$PWD/work/trial/$(printf 'pass-%02d' "$n")"
./software/filter-2.1/filter "$n" --input "$src" --output "$dst" --workers 8
```

The pass needs its own verified Census receipt, matching summary, run
identifier and catalogue digest. Other passes may still be running.
Filter checks the candidate schema, face alphabet, counts and face-derived
identifier. It uses Census's completed topology and uniqueness checks.
Raw disk output, an unfinished pass and earlier catalogues cannot enter
the production pipeline.

## Stopping, resuming and checking

For a new calculation, add `--through F` or `--through FE` to stop at that
catalogue. Without this option the last stage is FDE. Use a separate output
directory per pass. The default is `filter-runs/<Census run ID>/pass-NN`.

```sh
software/filter-2.1/filter "$n" --output "$dst" --status
software/filter-2.1/filter "$n" --input "$src" --output "$dst" --resume --workers 8
software/filter-2.1/filter "$n" --input "$src" --output "$dst" --verify
software/filter-2.1/filter "$n" --input "$src" --output "$dst" --replay all --workers 8
```

* `--status` reads committed progress while work is running.
* An interrupt preserves committed batches. Wait for outstanding workers to
  exit. If interrupted before journal creation, start the same command again.
  Otherwise use `--resume` without `--tune`. The worker count can change.
  Resume and replay check the exact source and runtime recorded in the journal.
* `--verify` checks all published stages by default. It reads each parent
  again and compares the order, IDs, evidence digests, counts, reports,
  labels and survivor files. It also checks the run summary.
* `--replay all` additionally reruns every exclusion. Replace `all` with
  the 64-character Census candidate ID to check a single exclusion. The
  Gram replay uses the integer Python implementation. Linear, semidefinite
  and rank tests check saved witnesses. Other routes repeat geometric checks
  on the input, including the recorded covers where applicable. Replay
  shares mathematical code with discovery and is a reproducibility check.

## What the tests establish

The domain is an embedded spherical polyhedron with **unit regular faces**,
proper face intersections, positive vertex defects and a nonempty closed
visibility kernel. Concave folds and coplanar seams are allowed. Closed
inequalities include equality. The kernel test must exclude both global
orientations. A search limit, inconclusive arithmetic or a remaining branch
provides no exclusion. An unexpected software error stops processing before
the incomplete stage is published.

| Stage | Necessary conditions and contradictions |
| --- | --- |
| [F](standard_support/METHOD.md) | Local Gram matrices, coupled fold intervals, linear and positive semidefinite constraints, distance minors and interval placements from face and trihedral seeds. |
| [FE](emptiness_support/METHOD.md) | Coupled vertex stars, belts, hinged panels and reflected caps. The [star network](star_support/METHOD.md) propagates the same fold constraints across the map. |
| [FDE](deeper_support/METHOD.md) | Distance completion, refined panels and symbolic one-hinge closure with forced reflections, half-turns and interval Taylor bounds. |

The first contradiction ends a stage for that map. Each later stage receives
only the preceding survivors. Floating-point solvers propose witnesses.
Rejection requires a certified contradiction using exact integers, outward
intervals or an exhaustive finite obstruction. No reference catalogue,
stored realization or former pass result is used to decide a map.

## Profiling and scale

Optional `--tune K` uses two disjoint samples of up to K maps each, selected
from this catalogue using its digest. The first proposes an ordering of F
tests by additional exclusions per unit time. The other estimates the two
costs from measured per-test times. Gram and the coarse fold test stay first.
Filter takes the proposal only when its estimated cost is lower. These
estimates can differ from actual parallel run times. Every candidate,
including both samples, goes through the chosen sequence from the start.
The sampler can change only the order of the same necessary conditions.
The chosen order, sample IDs and estimates are recorded in `tuning.json`.

Filter streams parents, limits the pending worker batches to three per
worker and writes a single disk-backed SQLite journal. Batches can finish
out of order. The journal records their parent positions, boundaries,
decisions and compressed evidence. Publication walks the parents in their
original order, checks both populations and digests, and atomically renames
each survivor file. A batch interrupted before commit is recomputed.
Disk usage grows with the number of parents and size of the evidence.
Per-stage rates measure the worker scan including journal writes. They
exclude tuning, precompilation and the ordered publication pass.

## Output for the next module

For Pass 8 the three catalogues are `8F.jsonl`, `8FE.jsonl` and
`8FDE.jsonl`. Each row keeps the Census ID, face cycles, counts and
provenance. Filter adds a one-based label at each stage in parent order.
Use `candidate_id` to compare maps across runs. Each stage has a JSON report
with counts, reasons and digests. The run summary is `summary.json`.
Preserve `filter.sqlite`, the reports, catalogues and `run.lock` together.
Copy only after the writer has exited. The input remains separate.
