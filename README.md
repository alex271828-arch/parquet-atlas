# Parquet Atlas

A private research snapshot of the classification of convex parquet polyhedra. A type records the incidence map of maximal faces and the angles at their corners. Mirror images count as one type. The catalogue records **53,319,718 finite types** in addition to four infinite families.

[Computational proof guide](paper/parquet-enumeration-guide.pdf) · [Classification overview](paper/parquet-atlas-classification.pdf) · [Family and pass table](results/tables/pass-matrix.csv) · [Interactive Atlas instructions](atlas/README.md) · [Paper outline](paper/parquet-paper-plan.pdf)

## Explore the results

The 28 enumeration passes and the 13 construction families describe the same finite catalogue. The pass is determined by the first face word present on the finished polyhedron in the [specified order](proof/input/order.tsv).

| Part | Recorded finite types | Where to begin |
|---|---:|---|
| First sixteen mixed words | 155 | [Pass counts](results/tables/pass-words.csv) |
| B | 53,252,615 | [Angular bases, cores and openings](paper/three-stages.pdf) |
| Constant words of lengths 20, 16, 12, 10, 8 and 6 | 60,629 | [Map registers and tables](results/README.md) |
| Five remaining words, including Z | 6,319 | [The five-word census](paper/angular-complete.pdf) |

The largest families are represented by construction choices and orbit counts. The [Atlas](atlas/README.md) lets you explore these choices and view individual examples.

## Generate fresh evidence

The [proof package](proof/README.md) covers all 28 passes. After installing the dependencies, generate the census from the face words and the mathematical reductions. The computation has no dependency on the deposited records, the historical scripts or the Atlas.

```sh
python3 -IBu proof/run.py fresh --task all --workers 32 --out build/all
python3 -IBu proof/check.py build/all --workers 32 --replay
```

The second command repeats every search. Omit `--replay` to check the ledgers and certificates without rerunning the rejected C++ branches. See [the mathematical guide](proof/census.tex) for the scope of the proof and the geometric prerequisites.

## Verify the records offline

From the checkout root, use Python 3.10 or newer. No third-party packages, network connection or historical programs are needed.

```sh
python3 -I -B proof/check.py --evidence
```

The [snapshot checker](release/snapshot.py) compares deposited records and checks their digests. To compare a completed census against the stored catalogue and Atlas, use `python3 -IBu release/snapshot.py --evidence --compare build/all`. Those checks alone cannot establish completeness of a search.

For a separate check of Atlas filters and local links, use Node.js 18 or newer.

```sh
node atlas/check.mjs
```

## Contents

* [proof/](proof/) contains the fresh computations, verifier, mathematical inputs and mathematical notes.
* [results/](results/) contains the existing map streams, ancestry tables and classification tables.
* [evidence/](evidence/) contains supporting records from the original searches.
* [paper/](paper/) contains the manuscript outline, mathematical notes and proof diagram, with source links.
* [atlas/](atlas/) contains the static interactive application, assets and consistency check.
* [history/](history/) preserves 4,324 original sources. Of these, 2,847 are in three ZIP files. Some original scripts depend on files within those archives.
* [release/](release/) provides the deposit manifest, comparison with the plan and portable export instructions.
* [planning/](planning/) records the original design for the proof and manuscript. Proposed files and commands there may be absent from this snapshot.

Review [NOTICE.md](NOTICE.md) before public distribution.
