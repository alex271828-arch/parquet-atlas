# Terminal growth and elementary openings in pass Z

**Current result** [Pentagon-preserving openings](UNIFORM.md) give the same generation rule for every deficit. The [full d = 9 census](../../../../output/z-universal/strict/growth/d9-complete/geometry9.json) has finished with 54 types, seven sources when every pentagon must survive, and three terminals if pentagons may disappear. Earlier partial runs below are timing controls.

[Proof](../../../../output/pdf/pass-z-elementary-openings.pdf) · [AMS-LaTeX](../reductions/elementary.tex) · [Results](../../../../output/z-universal/strict/terminal-growth) · [Full growth](README.md)

The scope is R and Z present, with d = 12 − p − u, p the number of pentagons, u the number of all-acute degree-five vertices. A contraction may lose either face kind. Terminal sweeps look for types that have no three-dimensional parent on the allowed alphabet. They cannot by themselves count all bodies.

## Reproduce

Use a fresh directory per run. From the project root, with the dependencies of [full growth](README.md) plus NetworkX, run the following for a terminal census at d = 11. For d = 12 use term_search.py. For d = 3 through 11 either generator applies. An optional `--seconds` argument limits wall time of growth alone. The default is unbounded.

```sh
G=research/z_universal/strict/growth
work=tmp/z-universal/example
python3.10 "$G/charged.py" run "$work/build" --d 11 --workers 4 --output "$work/results"
OPENBLAS_NUM_THREADS=1 python3.10 "$G/finish_terminals.py" --folder "$work/results" --d 11 --workers 4
python3.10 "$G/finish_terminals.py" --folder "$work/results" --d 11 --workers 4 --verify
```

Use `--partial` with the last two commands only when roots remain open. The output prefix is then `partial-`. All official files here are in [terminal-growth](../../../../output/z-universal/strict/terminal-growth). The rectangle controls use d12, d11 and d10 directly. The alternatives use charged/d11, charged/d10 and charged/d9.

* [term_search.py](term_search.py) builds the ordinary rectangle-rooted parallel worker with the [signed rank obstruction](rank.hpp). The first face paths in scan are exactly the unfinished paths, one per unpaired stub. Freeze every class touching them or a pentagon. Closed pentagon-free maps retain one dimension for scaling. The exceptional d = 12 type is protected. The C++ check is exact. For a minor of order k the squared Hadamard bound is 5^k. The product of the primes used exceeds the absolute bound at k ≤ 26, 52 and 75 respectively. Any modular nonzero minor certifies a nonzero integer minor. The last two fields of the worker log count patch and whole-map rank rejections.
* [charged.py](charged.py) puts every pentagon collar before every collar touching a five-acute apex and restricts roots to this combined list. Every d below 12 has a root. The worker still checks for R and Z. For separate deployment, the build and collect commands of parallel.py work via this entry point too. Copy rank.hpp in addition to the other build files. There are 2,079 roots, indexed from 0 to 2078.
* [finish_terminals.py](finish_terminals.py) tests candidate supports with [propagation.py](../reductions/propagation.py). Only the maps that would be terminal if realized go to the exact link and fold test. [audit_terminals.py](audit_terminals.py) compares against the separate completed full strata. It also checks by interval rejection every positive candidate on which the two root orders disagree.
* The archive is never an input of the terminal enumerators. A result with terminal_only in the summary cannot be replayed by the unrestricted fold verifier.

## Opening a terminal

[open_vertices.py](open_vertices.py) enumerates one step with each old vertex fixed, split in two, or opened to a polygon and each old edge receiving at most one strip. The two-copy calculation [matching.py](matching.py) also checks the projected linear equations separately. The default sources are the seven independently realized terminals of the three complete strata. Each program accepts `--verify` for exact replay. The second group below checks against the prior archive.

```sh
G=research/z_universal/strict/growth
OPENBLAS_NUM_THREADS=1 python3.10 "$G/matching.py" --workers 4
OPENBLAS_NUM_THREADS=1 python3.10 "$G/open_vertices.py" --workers 4

python3.10 "$G/../reductions/elementary.py" --check-masks
python3.10 "$G/audit_matching.py"
python3.10 "$G/opening_scope.py"
```

There are 33 computed parent–child pairs and 32 distinct children. Both orientations are identified. [The output](../../../../output/z-universal/strict/terminal-growth/openings/fan-types.jsonl) includes the source line, the face cycles and the vanishing edges of each contraction. The [scope audit](../../../../output/z-universal/strict/terminal-growth/openings/scope.json) concerns how many recorded children have an incoming step of the specified form. It does not assume that every step in a chain of ancestors has this form.

## Timed comparison at d = 9

The [unrestricted run](../../../../output/z-universal/strict/growth/d9-1800/summary.json) used 32 workers and 57,191.9 CPU seconds in 1,800.01 wall seconds for growth. It visited 3,361,593,701 states and exhausted 430 of 437 roots. The fifteen-minute condition for starting d = 8 was unmet. After identifying reflections, 2,049 angular maps gave 291 positive length systems. Interval tests excluded 106 and the flat-fold test excluded 131. The [54 verified maps](../../../../output/z-universal/strict/growth/d9-1800/partial-types9.jsonl) consist of 51 reducible maps and three terminals. The earlier five-minute run is separate.

The [terminal run](../../../../output/z-universal/strict/terminal-growth/charged/d9/summary.json) used a separate machine and 32 workers for 1,080.01 seconds. It exhausted 1,589 of 2,079 roots. Of 181 positive length systems, 102 would be reducible if realized. The remaining 79 gave 61 interval exclusions, 15 flat folds and [three terminals](../../../../output/z-universal/strict/terminal-growth/charged/d9/partial-terminal-types9.jsonl). Elapsed times exclude table preparation, transfer and geometric certification. Neither timed search exhausted the stratum. Results and root logs are saved. There is no within-root restart state.

The [audit](audit_d9.py) compares maps with the catalogue after both searches. It also reads all rectangle collars directly off the face cycles. The [comparison](../../../../output/z-universal/strict/terminal-growth/d9-comparison.json) gives the least-root verdicts and the count of distinct realized types containing each collar with adjacent 43333 corners, whether or not that collar is the least. The seven open zero-based roots 80, 136, 201, 202, 203, 204 and 218 account for 58.5% of the unrestricted states. They gave 23 positive systems so far, all excluded by interval tests. Among the 54 types, 25 have adjacent 43333 corners, always at collar 208. The other two words of 208 occur in the opposite order on open collar 218.

Replay the saved samples with these commands. Only the last command compares the results with the old catalogue.

```sh
G=research/z_universal/strict/growth
O=output/z-universal/strict
python3.10 "$G/finish_mixed.py" --d 9 --partial --folder "$O/growth/d9-1800" --verify
python3.10 "$G/finish_terminals.py" --d 9 --partial --folder "$O/terminal-growth/charged/d9" --verify
python3.10 "$G/audit_d9.py"
```
