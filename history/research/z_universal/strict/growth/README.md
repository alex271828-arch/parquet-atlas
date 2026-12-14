# Shared vertex growth with rectangles, deficits 3 through 12

**Whole pass.** The [independent census](sources/README.md) covers all deficits and yields 6,202 types up to reflection.

**Earlier results.** [Pentagon-preserving openings](UNIFORM.md) give the same generation rule for every deficit. The [full d = 9 census](../../../../output/z-universal/strict/growth/d9-complete/geometry9.json) has finished with 54 types, seven sources when every pentagon must survive, and three terminals if pentagons may disappear. Earlier partial runs below are timing controls.

[Proof, pp. 4–5](../../../../output/pdf/pass-z-simultaneous-contractions.pdf) · [159 maps](../../../../output/z-universal/strict/growth/types12.jsonl) · [470 verdicts](../../../../output/z-universal/strict/growth/verdicts12.jsonl)

## Complete replay for d = 12

The first command rebuilds all candidates from the alphabet, checks the exact positive length systems and replays the proofs on those candidates. The second generates all algebraic witnesses from scratch in a fresh directory. Neither command reads the old pass Z catalogue.

```sh
python3.10 research/z_universal/strict/growth/pass12.py
OPENBLAS_NUM_THREADS=1 python3.10 research/z_universal/strict/growth/pass12.py --output tmp/z-universal/fresh-12
```

Use Python 3.10, python-flint, z3-solver and a C++20 compiler with 128-bit integers. To generate new witnesses install NumPy, SciPy, mpmath and SymPy as well. On this Mac the replay took 16.4 seconds and the fresh run 41.3 seconds. The two outputs were byte-identical.

* [link_boxes.cpp](link_boxes.cpp) uses [the local link solver](../rectangles/collar.cpp) in every cyclic position at both ends of each edge. The Cauchy comparison table is disabled. Full interval rejection excludes 114 maps. A width or depth cutoff only supplies an initial guess.
* [recognize.py](recognize.py) proposes algebraic solutions to the link equations. It can temporarily identify nearly equal variables and use a square subsystem. Failure to find a certificate is an error. No exclusion rests on numerical recognition.
* [certify.py](certify.py) checks the root isolation interval and the complete Gram matrices over the specified number field. Entries use scaled exterior fold cosines in lexicographic order of undirected edges. Coefficients are in increasing degree order. Each value ends with a common denominator for its preceding coefficients. The two interval numerators have denominator 10^70. A matching weak solution with a flat crease excludes a strict solution by the Cauchy argument. There are 197 such exclusions and 159 strict realizations.
* [terminal.py](terminal.py) optionally checks the contraction split of the 470 candidates. Of the 42 with no possible smaller parent only [one is realized](../../../../output/z-universal/strict/growth/terminal-summary.json). The other 158 realized types admit a proper contraction.
* [audit12.py](audit12.py) optionally compares the full canonical maps with the earlier catalogue. Both set differences are empty. This is the sole step of this census reading the old archive.

## Parallel growth with pentagons

[Four-page proof](../../../../output/pdf/pass-z-terminal-rigidity.pdf) · [d = 11 types](../../../../output/z-universal/strict/growth/d11/types11.jsonl) · [d = 10 types](../../../../output/z-universal/strict/growth/d10/types10.jsonl) · [Partial d = 9](../../../../output/z-universal/strict/growth/d9-1800/partial-geometry9.json)

The two complete enumerations and both timed samples use the same rectangle menu, charges and growth procedure as the d = 12 control. Each job has 32 workers. Times below are wall seconds for growth alone. The search for d = 11 was also repeated using the serial enumerator. Its node count, rooted map count and all positive map keys agree. Both rented hosts reproduced all 287,240 d = 12 states.

| d | Seconds | Roots finished | Angular | Positive | Interval exclusions | Flat | Strict | Terminal |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 4.61 | 437 | 79 | 27 | 19 | 3 | 5 | 1 |
| 10 | 154.04 | 437 | 2,151 | 761 | 584 | 84 | 93 | 5 |
| 9, charged roots and rim propagation | 234.83 | 2,079 | 2,260 | 308 | 120 | 134 | 54 | 3 |
| 9, sample | 300.02 | 321 | 992 | 188 | 72 | 81 | 35 | — |
| 9, sample | 1,800.01 | 430 | 2,049 | 291 | 106 | 131 | 54 | 3 |

For a fresh independent run on a POSIX host use the Python and compiler dependencies listed above. Use a fresh output directory for each run. The default worker budget of zero seconds means no time limit. Change d to 11 to repeat the other complete run.

```sh
d=10
G=research/z_universal/strict/growth
work=tmp/z-universal/replay-d$d
python3.10 "$G/parallel.py" run "$work/build" --d "$d" --workers 32 --output "$work/results"
OPENBLAS_NUM_THREADS=1 python3.10 "$G/finish_mixed.py" --folder "$work/results" --d "$d" --workers 4
```

[parallel.py](parallel.py) also has separate `build DIR` and `collect DIR --d D --output OUT` modes. Between them compile `c++ -O3 -std=c++17 parallel.cpp -o search` in DIR, then run `./search table 0 436 10 d10.maps 32 >d10.log 2>d10.stats` there. The last optional argument limits elapsed seconds. [The scheduler](../../comparison/split_vertex.cpp) shares whole subtrees and accounts for the outstanding tasks per root. An unfinished root causes collection to write only a partial list. Exact replays on the saved outputs use the following commands.

```sh
G=research/z_universal/strict/growth
python3.10 "$G/finish_mixed.py" --d 11 --verify
python3.10 "$G/finish_mixed.py" --d 10 --verify
python3.10 "$G/finish_mixed.py" --d 9 --verify --folder output/z-universal/strict/growth/d9-complete
python3.10 "$G/finish_mixed.py" --d 9 --partial --verify
python3.10 "$G/finish_mixed.py" --d 9 --partial --verify --folder output/z-universal/strict/growth/d9-1800
```

[pentagon_links.py](pentagon_links.py) adds the negative root of x² − x − 1 for twice the cosine of 108°. The scaled fold variable is the exterior fold cosine times both neighboring sector sines. The proof checks all link Gram entries, cyclic orientations, strictness and equality on shared edges. The partial path checks only the recorded prefix of the search. It can never certify a whole stratum.

Optional controls use [audit_mixed.py](audit_mixed.py) with `--d 10 --archive --verify` and likewise for 11 to compare the canonical map sets and check the saved list of terminal types. The [rank controls](rank_controls.py) use NetworkX to check [the patch obstruction](../reductions/README.md) on all positive candidates. They independently compare graph sinks with the inclusion-minimal binary zero sets from the older enumeration.

## Bounded experiment across ten deficits

From the project root, with Python 3.10, python-flint, z3-solver and a C++17 compiler supporting 128-bit integers, run

```sh
python3.10 research/z_universal/strict/growth/run.py
```

The trial starts from the five angle words, requires both a rectangle and a trapezoid, and reads no catalogue. It tests how far one enumeration can cover all ten deficits. A search cap leaves a root open. Finishing all roots proves coverage by a list of candidates. The subsequent independent runs above exhaust deficits 10 through 12. Deficits 3 through 9 remain open in this approach.

## Procedure

1. Generate the complete angular collar menu using [the shared tables](../../comparison/shared_growth.py) with 128 cosine cells and 128 subdivisions per independent fold. Require positive defect, the strict link inequalities and compatible folds. There are 148 oriented vertex words and 12,234 collars up to face symmetry. Propagation leaves 4,983 collars, including 437 for rectangles. Start each map at its least rectangle collar in the generated order.
2. Grow whole vertex stars using [the original enumerator](../../comparison/vertex_growth.cpp), including its complementary disk defect bound. The program uses a temporary source copy to insert the [side test](metric.hpp) after each scan. At each free half-edge try all legal existing partners and new stars. Equalize triangle sides, opposite sides of rectangles and parallelograms, and the legs of a trapezoid. Reject an equality between a long base and the corresponding short base or leg. Three consecutive corners already determine a quadrangle and its fourth side whenever the sector word forces a quadrangle.
3. Keep all compatible deficits simultaneously. At a vertex write the defect in degrees as $12j+30h$ with $j$ pentagon sectors, and let $a$ be 1 for the word 33333 and 0 otherwise. The three nonnegative charges are $h-2a$, $2j+5h$ and $j+5a$. Their totals are respectively $2d$, $120$ and $5(12-d)$ by total defect, five corners per pentagon, and $d=12-p-u$. The third is redundant at closure but useful for pruning. The worker replaces the table's placeholder inventory before visiting any root.
4. Identify closed angle-labelled maps up to reflection by [canonical traversal](../../openings/canon.py) and solve the [exact linear face equations](../../openings/direct.py) with all shared lengths strictly positive. Intersecting fold cells and positive lengths are necessary conditions. They leave open whether a global strict convex fold exists.

## Outputs

[Summary](../../../../output/z-universal/strict/growth/summary.json) lists counts, root words and the zero-based open root indices per deficit. [Positive candidates](../../../../output/z-universal/strict/growth/positive.jsonl) contains only maps from deficits with all roots exhausted. Each line gives the deficit and an array of pairs of vertex cycle and corresponding angle labels. All intermediate maps and the compiled worker are temporary. The option `--output DIR` selects another directory.

The default `--cap 10000` applies separately to each root and deficit in a common search tree. If deficit 12 is still open, `--retry-12 500000` reruns that deficit alone from scratch. The second row for deficit 12 supersedes the first. The shared tree and the isolated run can choose different branching orders. Counts from an incomplete run describe the portion visited and give no estimate of the fraction completed.

## Default run

The shared sweep visited 12,321,819 states. Of the 437 roots, 204 finished at every deficit. Each row counts distinct angular maps up to reflection and the subset admitting positive lengths.

| Deficit | Roots open | Angular maps | Positive |
|---|---:|---:|---:|
| 3 | 141 | 575 | 0 |
| 4 | 193 | 1,183 | 44 |
| 5 | 205 | 726 | 39 |
| 6 | 223 | 680 | 83 |
| 7 | 215 | 94 | 4 |
| 8 | 197 | 473 | 178 |
| 9 | 158 | 163 | 50 |
| 10 | 93 | 494 | 302 |
| 11 | 34 | 34 | 18 |
| 12 | 7 | 543 | 443 |
| 12, rerun | 0 | 579 | 470 |

The rerun visited 287,240 states. Only the 470 positive maps at deficit 12 enter the JSON Lines output. The zero in the first row applies solely to the bounded prefix at deficit 3.

## Terminal maps and their openings

The [terminal-only search and inverse controls](TERMINALS.md) add a rank test during growth, a second root order for d < 12, and a one-step opening enumerator for seven terminal maps. The ordinary census above keeps reducible types.
