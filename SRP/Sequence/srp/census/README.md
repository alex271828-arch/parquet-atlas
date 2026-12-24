# Census

Census enumerates spherical face maps by largest face size. Its geometric tests give necessary conditions for a star-shaped unit-edge realization. Filter and Swift process the surviving candidates.

## Requirements by pass

Use Python 3.10 on a 64-bit Unix system. A fresh run needs the following tools in addition to the standard library.

| Pass | Additional tools | Purpose |
| --- | --- | --- |
| 3, 4, 5, 6 | C++17 compiler and `sort` | Grow and merge complementary disks |
| 7, 9, 11 | `python-flint==0.9.0` | Bound the folds of a marked polygon with Arb intervals |
| 8, 10 | Both sets of tools | Prove the odd-face exclusions first, then grow disks |

The compiler must support signed 128-bit integers. Set `CXX` to override `c++`. Only the disk stages compile an executable in the run directory. Install the Python binding for marked-face proofs with `python -m pip install python-flint==0.9.0`.

`--plan`, `--status` and `--verify` (including `--deep`) work with the standard library alone. `--links` uses FLINT only for 7, 9 and 11. Once the odd-face proofs have verified receipts, `--resume` can continue disk growth without FLINT. Resume and verification check the source digests for the selected plan. Keep the original source with any older checkpoints.

## Running Census

From the Sequence directory, run

```sh
./census all --plan
./census 4 --links
./census 4 --output run-4 --workers 4 --deep
./census 4 --output run-4 --verify --deep
./census all --output run-all --workers 32 --deep
```

Start in a fresh output root. Repeat the selection and root with `--status` or `--resume` to inspect or continue a run. A disk pass accepts `--seconds` to pause growth. Incomplete searches return nonzero.

## Proof order and outputs

- [census.py](census.py) schedules the passes, records the runtime and source digests, and manages checkpoints and receipts.
- [combinatorics.py](combinatorics.py) generates cyclic vertex words using positive defect, the spherical polygon inequality and compatibility at both ends of an edge. It also gives the canonical encoding of maps.
- [marked.py](marked.py) handles 11, 9 and 7. The proof covers finite folds and closed dyadic intervals. Each proof records its partition in `coverage.sqlite` and the outcome in `result.json`. Passes 10 and 8 include an auxiliary proof of the odd-face exclusions in the enlarged alphabet.
- [heptagon.py](heptagon.py) changes the marked face to settle the remaining heptagonal collars.
- [disk.py](disk.py) handles 10, 8, 6, 5, 4 and 3. Every collar needs either a replayed exclusion or an exhausted complementary disk search by [disks.cpp](disks.cpp). The driver merges canonical maps in both orientations.
- [verify.py](verify.py) checks coverage, incidence, topology, defect, uniqueness and catalogue digests. With `--deep` it independently checks canonical labelling. The audit checks the proof records without repeating the full search.

Keep the output root intact. Filter reads `pass-NN/candidates.jsonl` with the pass summary, run manifest and `receipts/pass-NN.json`. Match maps by `candidate_id`. Each row gives the oriented faces, combinatorial counts and provenance. Only a fully verified run writes `complete.json`.

## Disk boundary compatibility

On an oriented boundary edge, a candidate word starts with the two incident face sizes in that order. [The disk worker](disks.cpp) numbers these words locally, in order, and uses one bit per word. The largest such list has 33 entries across the six disk passes. Loading a domain with more than 64 choices on an edge fails explicitly.

At a boundary vertex with one gap, the missing walk has a prescribed length. With several gaps, the worker allows all positive lengths up to the maximum that leaves at least one corner for each other gap. The masks for these two cases come from the same minimum-defect table. At each vertex the worker keeps only words with a partner on the adjacent edge. After fixing the first tile, zero remaining steps mean the same tile covers both edges. Repeating the intersections to a fixed point enforces arc consistency. Reading the set bits from low to high preserves the growth order.

## Sharing a large collar

`--workers` limits the total number of simultaneous searches. The driver assigns whole collars first. When workers become idle, an active worker can divide its remaining search. It checks for requests every 25,000 new nodes. With one worker no further subdivisions are made.

Number the children of each patch in growth order, starting at zero. A path is the sequence of these numbers. In lexicographic order each subtree is an interval. At the first unvisited path, the worker lists later siblings along the path to the root. The driver chooses cut points from this list, preferring shallow branches. The first interval retains the work already done. Each cut ends one interval and starts the next. A worker reconstructs the ancestors needed to reach its interval and caches fillings only for complete subtrees inside it.

During a split, `parts/R/plan.json` records the interval starts of collar R. Each part has its own journal and cursor. Resume may change the worker count. The driver checks each interval and journal length, joins the journals in path order, then publishes `coverage/R.done`. Only then can another collar cite R for pruning. The receipt for a divided collar gives total nodes, total bytes and the number of parts, followed by the counts and endpoints of each half-open interval. The verifier checks adjacency, both outer endpoints and the totals.

Separate caches may change the multiplicity of raw rows and the number of visits. The catalogue keeps one copy of each canonical map with its least collar number.

Run `python -m unittest discover -s tests/census` from the Sequence directory.
