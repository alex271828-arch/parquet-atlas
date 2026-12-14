# Parquet Atlas

A private research snapshot of the classification of convex parquet polyhedra. A type records the incidence map of maximal faces and the angles at their corners. Mirror images count as one type. The catalogue records **53,319,718 finite types** in addition to four infinite families.

[Classification overview](paper/parquet-atlas-classification.pdf) · [Family and pass table](results/tables/pass-matrix.csv) · [Interactive Atlas instructions](atlas/README.md) · [Paper outline](paper/parquet-paper-plan.pdf)

## Explore the results

The 28 enumeration passes and the 13 construction families describe the same finite catalogue. The pass is determined by the first face word present on the finished polyhedron in the [specified order](proof/input/order.tsv).

| Part | Recorded finite types | Where to begin |
|---|---:|---|
| First sixteen mixed words | 155 | [Pass counts](results/tables/pass-words.csv) |
| B | 53,252,615 | [Angular bases, cores and openings](paper/three-stages.pdf) |
| Constant words of lengths 20, 16, 12, 10, 8 and 6 | 60,629 | [Map registers and tables](results/README.md) |
| Five remaining words, including Z | 6,319 | [The five-word census](paper/angular-complete.pdf) |

The largest families are represented by construction choices and orbit counts. The [Atlas](atlas/README.md) lets you explore these choices and view individual examples.

## Verify the records offline

From the checkout root, use Python 3.10 or newer. No third-party packages, network connection or historical programs are needed.

```sh
python3 -I -B proof/check.py --evidence
```

For a separate check of Atlas filters and local links, use Node.js 18 or newer.

```sh
node atlas/check.mjs
```

The [checker](proof/README.md) tests the deposited records against one another and checks their digests. A fresh independent enumeration remains to be implemented in the consolidated package. Neither the checker nor the Atlas establishes completeness of the geometric searches.

## Contents

* [proof/](proof/) contains the portable record checker, conventions and mathematical inputs.
* [results/](results/) contains the existing map streams, ancestry tables and classification tables.
* [evidence/](evidence/) contains supporting records from the original searches.
* [paper/](paper/) contains the manuscript outline, mathematical notes and proof diagram, with source links.
* [atlas/](atlas/) contains the static interactive application, assets and consistency check.
* [history/](history/) preserves 4,324 original sources. Of these, 2,847 are in three ZIP files. Some original scripts depend on files within those archives.
* [release/](release/) provides the deposit manifest, comparison with the plan and portable export instructions.
* [planning/](planning/) records the design for the future proof and manuscript. Proposed files and commands there may be absent from this snapshot.

Review [NOTICE.md](NOTICE.md) before public distribution.
