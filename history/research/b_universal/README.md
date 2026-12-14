# Ordinary cores and openings in pass B

[Three-stage construction from angular bases](stages/README.md) · [Short proof](../../output/pdf/three-stages.pdf)

[Enumeration and proof](../../output/pdf/pass-b-enumeration.pdf) · [AMS-LaTeX](pass-b-enumeration.tex) · [Driver](run.py) · [Totals](../../output/b-universal/complete/result.json)

We work in the residual alphabet of the project. The classification identifies reflections. The independent calculation has two levels of contraction. First, an edge between two 566 ends across the 6 sectors contracts to an alternating 3535 contact. The result is the ordinary core. Then erase the other eligible 66 diagonals, remove complete pentagonal wheels and suppress rectangular bevels. The result is an angular base. It can lack a positive solution of its own edge equations.

| Angular bases | Bases | Ordinary cores outside decorations | PP types |
|---|---:|---:|---:|
| Five words with positive lengths | 154 | 2,155 | 27,885,317 |
| Five words without positive lengths | 69 | 902 | 1,137,852 |
| B or H, largest label six | 370 | 2,487 | 1,295,479 |
| Largest label eight | 11 | 282 | 282 |
| Largest label ten without adjacent decagons | 119 | 544 | 16,850 |
| Largest label twelve, sixteen or twenty | 2 | 3 | 120 |
| **Ordinary subtotal** | **725** | **6,373** | **30,335,900** |
| Adjacent decagons | 173 | — | 22,916,715 |
| **Total** | **898** | **6,373** | **53,252,615** |

Every decorated type is its own ordinary core. The 173 bases generate that branch by independent bevels of disjoint edges. The program counts symmetry orbits for which at least one B appears. It never needs to create 23 million files or maps.

## Reproduction

Use the project Python 3.10 environment with python-flint, NumPy, SciPy, mpmath, SymPy, NetworkX and z3-solver, a C++20 compiler with 128-bit integers and a POSIX system supporting fork. Run from the project root with assertions enabled. The new worker enumerates all seven words simultaneously, including bases on T, R, P, A, Z alone. Neither a pass B nor a pass Z catalogue is required. See the paper for the separate geometric inputs for large faces.

```sh
python3.10 -B research/b_universal/run.py --workers 32
```

This runs all branches, then assembles the census. It writes under `output/b-universal` and uses `tmp/b-universal` for builds. To preserve an existing run, use a separate project copy. The default driver needs no earlier pass B catalogue. Each branch runs in its own interpreter. A failed check or unresolved decision stops assembly.

1. [seven/all.py](seven/all.py) generates every contributing base on the seven words. The search starts at a B or H collar in the first range. The complementary range marks a face that will become B. It includes every five-word case and allows a hexagon with any of the three remaining collars. The same search covers both sides of the mirror distinction. No list of edits or special starting map is supplied.
2. [openings.py](openings.py) checks the model at optional contacts, determines feasible choices by exact linear algebra and counts unmarked types under the full group of the core. It checks the incidence representation of the single 30-contact case before using the circulation count.
3. [eight/eight.py](eight/eight.py), [ten/assemble.py](ten/assemble.py) and [c20.py](c20.py) treat the larger labels. [ten/count.py](ten/count.py) counts ordinary decagonal openings. [ten/orbits.py](ten/orbits.py) verifies the paired bases and counts independent bevels, including the overlap of T22 and Q25.
4. [complete.py](complete.py) recomputes the angular base of every ordinary core, checks disjointness and sums the multiplicities. Use `run.py --combine` to repeat just this last step. Adding `--compare` runs the independent graph check and compares all 6,373 full codes and their individual counts against the earlier archive. That optional step needs the historical comparison files, the previously derived five-word sets from [pass Z](../z_universal/strict/growth/sources/README.md) and [the nonmetric calculation](five/README.md), and the [mirror calculation](mirrors/README.md).

## Seven-word search on two computers

The single command above runs the two root ranges sequentially. Alternatively, on each machine build the worker under the same project sources. Use a fresh work directory.

```sh
D=research/b_universal/seven
W=tmp/b-universal/seven/fresh
python3.10 -B "$D/all.py" --mode prepare --work "$W"
```

Run the first line below on one machine and the second on the other.

```sh
(cd "$W/ordered" && Z_TIMING_LOG=g.progress ./search table 0 694 0 g.maps 32 >g.log 2>g.stats)
(cd "$W/marked" && Z_TIMING_LOG=g.progress ./search table 0 500 0 g.maps 32 >g.log 2>g.stats)
```

Collect `g.maps`, `g.log` and `g.stats` in their respective subdirectories under one work directory. The driver checks the full roster of completed roots and the recorded totals for each run. Use the first command below for assembly and replay. The last command can also check the stored canonical maps and witnesses independently of the workers. It starts after growth.

```sh
O=output/b-universal/seven
python3.10 -B "$D/all.py" --mode assemble --work "$W" --workers 6
python3.10 -B research/b_universal/openings.py "$O" --workers 6
python3.10 -B "$D/finish.py" "$O/raw.json.gz" "$O" --workers 6 --verify-only
```

[Coverage](../../output/b-universal/seven/coverage.json) · [Screening](../../output/b-universal/seven/screen.json) · [Inverse choices](../../output/b-universal/seven/generate.json) · [Final certificates](../../output/b-universal/seven/proofs.jsonl.gz)

## Reading the output

The [base table](../../output/b-universal/complete/bases.tsv) indexes [all 898 bases](../../output/b-universal/complete/all-bases.json.gz). The [ordinary fibres](../../output/b-universal/complete/fibres.tsv) give the index in the [725-base list](../../output/b-universal/complete/bases.json.gz) for each [ordinary core](../../output/b-universal/complete/cores.json.gz) outside decorations, and its opening count. All indices are zero-based. Each map is an array of triples giving the angle label, next dart and twin. The full tuple distinguishes maps. Hashes identify rows across files.

After assembly, [seven/explicit.py](seven/explicit.py) restricts to bases with B or H and takes the difference from the independent two-mirror set. It materializes every eligible opening, tests the uncorrected edge equations on the resulting map, contracts it back and compares the full codes up to reflection. It also runs as the last optional comparison step. The [781 maps](../../output/b-universal/complete/types-101.jsonl.gz) list faces as pairs of cyclic vertex indices and corresponding corner labels. They can be joined to the [101 cases](../../output/b-universal/complete/cases-101.tsv) by ordinary base index.

Compile from this directory with `tectonic --only-cached --outdir ../../output/pdf pass-b-enumeration.tex`.

## Partial pentagons

With t = (√5 − 1)/2, four consecutive sides of P satisfy −a − tb + tc + d = 0. For an open path the incoming side precedes the outgoing sides. Appending it instead can cross an unknown side. The new census uses the corrected [ordering](five/flex.hpp) in both workers. The earlier partial-pentagon calculation is superseded. A simple regression example has consecutive lengths 2, 1, 1, 2, 1−t. The first four satisfy the identity. Moving the first side after the next three would give the invalid window 1, 1, 2, 2. For a full worker check, after preparation enter the ordered directory and run the following command.

```sh
./search table 167 167 0 regression.maps 1
```

The correct run visits 42 nodes and returns five maps. The erroneous order returned only four. The corrected growth calculation starts afresh in both ranges. No exceptional case is inserted by hand.

## Earlier work

The [angular reduction paper](../../output/pdf/pass-b-bases.pdf), [five-word proof](../../output/pdf/pass-b-five-nonmetric.pdf) and [mirror paper](../../output/pdf/pass-b-mirrors.pdf) record the state at their respective dates. The following historical commands start from the older archive. They are separate from the independent enumeration.
## Reconstruction and separate checks

```sh
python3.10 -B "$D/census.py" derive --workers 5
python3.10 -B "$D/census.py" generate --workers 5
python3.10 -B "$D/census.py" compare
python3.10 -B "$D/certify_small.py" "$O/survivors.json.gz" "$O/small" --workers 5
python3.10 -B "$D/replay.py" --workers 5
python3.10 -B "$D/audit.py"
```

* **derive** reads the ordinary cores, applies [fusion](fusion.py), [wheel removal](wheels.py) and [bevel removal](bevels.py), and exports [the bases](../../output/b-universal/bases.json.gz) as bare angle-labelled maps. Each map is a list of triples giving the corner label, successor and twin of each dart, with indices starting at zero. No locations of prior operations are stored.
* **generate** reads only that list, or another file via --bases. It tries all inverse choices, canonicalizes full tuples, tests for a possible B, propagates [exact folds](fold_test.py), and runs [shared length feasibility](length_test.py). This is an upper bound conditional on the supplied bases. The necessary test omits equations on faces above six sides. [Stage counts](../../output/b-universal/generate.json).
* **compare** reads [the generated tuples](../../output/b-universal/survivors.json.gz) and the archive and checks full set equality. All three commands accept --out.
* **certify_small** uses full face closure on labels 3 through 6. It reuses the Z proof's strict Gram verifier and outward-rounded interval code. Every ordinary site whose specified diagonal fails the angular condition must stay closed. The exact phase-I test checks the integer witness or separating row on every call. A failure to recognize a field is reported as unresolved and raises an error.
* **replay** checks the two sets of stored strict witnesses without numerical recognition and repeats all interval rejections. **audit** checks the independent lists against the archive and partitions the old counts by angular base. The last column of the paper's final table uses archived opening multiplicities.
* [rank.py](rank.py) and the [anchorless pilot](anchorless/README.md) are exploratory diagnostics. Neither enters the proof.

Compile the paper from this directory with `tectonic --only-cached --outdir ../../output/pdf pass-b-bases.tex`.

Run `python3.10 -B research/b_universal/example.py` to verify the obstruction and strict child in the last section of the paper.
