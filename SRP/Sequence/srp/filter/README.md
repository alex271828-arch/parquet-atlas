# Filter

Filter reads a verified Census and produces the successive survivor lists F, FE and FDE. Each exclusion requires a contradiction. An inconclusive bound or an exhausted search budget leaves the map in the catalogue. Swift determines the realizations of the final survivors.

## Requirements by stage

Use Python 3.10 on a 64-bit Unix system. The package versions for the reference calculation are in [requirements.txt](../../requirements.txt).

| Operation | Python packages beyond the standard library | C++17 compiler |
| --- | --- | --- |
| F | NumPy, SciPy, Clarabel | Yes |
| FE and FDE | python-flint | Yes |
| `--status` and `--verify` | None | No |
| `--replay` | Depends on the recorded rejection | Depends on the check |

The compiler must support signed 128-bit integers. Set `CXX` to override `c++`. The [shared build cache](../native.py) binds each compiled kernel to the compiler, its flags, the platform, the source and its headers. Workers use one numerical-library thread apiece.

## Run

From the Sequence directory, use a fresh output location for each run. A single pass accepts a Census run root, a pass directory or its `candidates.jsonl` file.

~~~sh
./filter 3 --input work/census --output work/example/pass-03 --workers 2
./filter all --input work/census --output work/filter --workers 8
~~~

For a single pass, `--through F` or `--through FE` stops after publication of the specified list. The following commands may run in separate Python environments. Only the first needs the numerical optimization packages. Only the second needs FLINT.

~~~sh
./filter 4 --input run-4 --output work/example/pass-04 --through F --workers 8
./filter 4 --input run-4 --output work/example/pass-04 --resume --workers 4
./filter 4 --output work/example/pass-04 --status
./filter 4 --input run-4 --output work/example/pass-04 --verify
~~~

Resume requires the original source and Census input. The journal checks the runtime of each unfinished stage against its first batch. A completed stage requires no further computation to start the next one. The worker count may change. Retain the original source for checkpoints created by earlier releases.

## Reading the proof

[filter.py](filter.py) gives the test order and the rule for checking each rejection. Begin with `evaluate_f`, `evaluate_fe` and `evaluate_fde`. [journal.py](journal.py) handles the input, parallel batches and publication. Neither module loads a geometric method at startup.

### F

All passes use the same eight tests. Passes 5, 6 and 10 have their own orders to reduce cost.

* [folds.py](folds.py) bounds the face angles, checks local Gram conditions and covers four-valent folds at resolutions 256 and 1024. It also contains the Python replay of [gram.cpp](gram.cpp).
* [proposals.py](proposals.py) uses numerical linear algebra and optimization to propose witnesses. Clarabel is used only for positive semidefinite witnesses.
* [certificates.py](certificates.py) reconstructs the equations and checks integer multipliers, residual bounds and forbidden minors. Large distance calculations use [distance.cpp](distance.cpp) with an arbitrary-precision fallback.
* [placement.py](placement.py) starts from a face or a trihedral fan, retaining both signs at sphere intersections. A visibility contradiction must hold in both global orientations.

### FE

* [stars.py](stars.py) intersects the constraints at the two ends of each edge. The [network search](network.cpp) uses local Gram and fold bounds, affine relations and restrictions from panel covers.
* [belts.py](belts.py) tests signed hinge compatibility around polygonal belts and checks folded polygonal rings.
* [panels.py](panels.py) constructs and covers [hinged panels](panel_cover.cpp) and [reflected caps](mirror_cover.cpp). A cover with an unexamined cell cannot certify emptiness.

### FDE

* [completion.py](completion.py) completes squared distances using affine relations on regular faces, then adds these constraints to the panel covers.
* [construction.py](construction.py) chooses a starting face and a hinge, then constructs the sphere intersections and closing equations.
* [lifts.py](lifts.py) eliminates forced coincidences by reflection, adds Gram conditions and simplifies the equations. Its exact chord calculations in ℚ(√5) apply only to supported face sizes.
* [symbolic.py](symbolic.py) compiles the equations for the [interval search](taylor_screen.cpp). Exclusion requires exhaustion of both closed charts, including their boundaries and every unresolved height sign.

The Taylor search evaluates constants once per chart. At each height it first checks whether the squared height can be nonnegative. It then tests each constraint as soon as its operands are available. To do this the compiler works backwards from each constraint, marking the first use of every intermediate expression. Within a group it preserves the original order, so every operand precedes its use. If the branch survives, the remaining expressions are evaluated before the next sign choice. The subdivision order, work limits and tests for complete coverage are unchanged.

On AArch64 with NEON, the [interval kernel](interval_kernel.hpp) stores a bound `[l,u]` as the pair `(-l,u)`. One upward rounding step in both lanes rounds both endpoints outwards. Multiplication compares all four endpoint products. Other targets use scalar arithmetic, which can also be selected at compile time with `-DSRP_NO_NEON`. Both variants use the same Taylor bound. For cell radius `r` and derivative interval `[a,b]`, the error interval has radius `r max(|a|,|b|)`, rounded upwards unless the product is exactly zero.

New symbolic certificates use `symbolic-single-hinge-taylor-v2`. Early exits can change the count of Taylor refinements. The certificate checker uses the original evaluation order for individual v1 proofs and verifies all counters for both formats. A saved run journal still requires the source that created it.

## Verification and replay

`--verify` checks the Census receipt, the identity and order of every parent, the saved decisions, counts, labels, digests and published files. `--replay` additionally checks geometric evidence. For one pass, substitute a full `candidate_id` for `all` to check an individual rejection.

~~~sh
./filter 3 --input work/census --output work/example/pass-03 --replay all --workers 4
~~~

Linear, semidefinite and rank witnesses are checked without numerical optimization. Gram and fold replays use integer bounds. Placement replay uses NumPy and SciPy. FE and FDE reconstruct the geometric exclusions using FLINT and the relevant compiled kernels. Replay shares mathematical code with the search.

## Files

Each result keeps its `candidate_id` and acquires a consecutive stage label. For pass 3 the survivor lists are `3F.jsonl`, `3FE.jsonl` and `3FDE.jsonl`. The JSON reports beside them and `summary.json` give counts, reasons and digests.

The SQLite journal records each parent row, byte offset, candidate ID, verdict and evidence. Parallel batches may finish out of order. Only committed batches survive interruption. Publication scans the parents in their original order and accounts for every row. Keep `filter.sqlite` and `run.lock` with the output. The nine-pass driver also writes `selection.json` and `complete.json`.

Run `python -B -m unittest discover -s tests/filter -v` from the Sequence directory.
