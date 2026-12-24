# Parquet Atlas

This public repository contains the paper *Parquet Polyhedra*, the computational proof and the classification data. A type records the incidence map of maximal faces and the angles at their corners. Mirror images count as one type. The catalogue records **53,319,718 finite types** in addition to four infinite families.

**[Parquet Polyhedra (PDF)](paper/parquet-polyhedra.pdf)** · [AMS-LaTeX source](paper/parquet-polyhedra.tex)

[Computational proof guide](paper/parquet-enumeration-guide.pdf) · [Classification overview](paper/parquet-atlas-classification.pdf) · [Family and pass table](results/tables/pass-matrix.csv) · [Public Atlas](https://alex271828-arch.github.io/parquet-polyhedra/classification.html)

**[Parquet Polyhedra and Their Normal Fans (PDF)](normal-fans/paper/paper.pdf)** · [Source and figures](normal-fans/paper/) · [Proof scripts](normal-fans/proofs/) · [PFan Atlas](https://alex271828-arch.github.io/parquet-polyhedra/pfans/)

The [normal-fan proof](normal-fans/) obtains the same count from 141 maximal fans and 4,958 cores. The PFan Atlas lets you choose a fan and a core, apply generators and find the resulting type in the PP Atlas.

**[The classification of star-shaped polyhedra with regular faces (PDF)](SRP/paper/srp-classification.pdf)** · [SRP Atlas](https://alex271828-arch.github.io/parquet-polyhedra/srp/) · [Sequence 1.2](SRP/) · [Programs by section](SRP/Sequence/SCRIPT_INDEX.md) · [Download ZIP](https://github.com/alex271828-arch/parquet-atlas/raw/refs/heads/main/SRP/Sequence-1.2.zip)

## Explore the results

The 28 enumeration passes and the 13 construction families describe the same finite catalogue. The pass is determined by the first face word present on the finished polyhedron in the [specified order](proof/input/order.tsv).

| Part | Recorded finite types | Where to begin |
|---|---:|---|
| First sixteen mixed words | 155 | [Pass counts](results/tables/pass-words.csv) |
| B | 53,252,615 | [Angular bases, cores and openings](paper/three-stages.pdf) |
| Constant words of lengths 20, 16, 12, 10, 8 and 6 | 60,629 | [Map registers and tables](results/README.md) |
| Five remaining words, including Z | 6,319 | [The five-word census](paper/angular-complete.pdf) |

The largest families are represented by construction choices and orbit counts. Explore them in the [public Atlas](https://alex271828-arch.github.io/parquet-polyhedra/classification.html). The [Atlas repository](https://github.com/alex271828-arch/parquet-polyhedra) is the sole maintained source of the site. This project pins a specific revision for comparisons.

## Download the project

Anyone can read the [paper](paper/parquet-polyhedra.pdf) and [proof package](proof/) without a GitHub account. To download the full history and the version of the Atlas used for comparison, run

```sh
git clone --recurse-submodules https://github.com/alex271828-arch/parquet-atlas.git
cd parquet-atlas
```

The [ZIP download](https://github.com/alex271828-arch/parquet-atlas/archive/refs/heads/main.zip) includes the manuscript, proof, results and research archives. GitHub omits the contents of the Atlas submodule from ZIP downloads. The proof runs independently of the Atlas. For the [optional Atlas checks](#optional-atlas-checks), use the Git command above.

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

The [snapshot checker](release/snapshot.py) compares deposited records and checks their digests. Those checks alone cannot establish completeness of a search.

## Optional Atlas checks

Initialize the [Atlas submodule](atlas/README.md) from the repository root. The first command downloads the pinned revision. The second checks filters and links offline with Node.js 18 or newer.

```sh
git submodule update --init -- atlas/site
node atlas/check.mjs
```

After generating a combined census, run `python3 -IBu release/snapshot.py --evidence --compare build/all` to compare it with the stored catalogue and pinned Atlas.

## Contents

* [proof/](proof/) contains the fresh computations, verifier, mathematical inputs and mathematical notes.
* [results/](results/) contains the existing map streams, ancestry tables and classification tables.
* [evidence/](evidence/) contains supporting records from the original searches.
* [paper/](paper/) contains the manuscript, its source and build instructions, the earlier outline and supporting notes.
* [atlas/](atlas/) contains the consistency check and a Git submodule pointing to the public Atlas.
* [history/](history/) preserves 4,324 original sources. Of these, 2,847 are in three ZIP files. Some original scripts depend on files within those archives.
* [release/](release/) provides the deposit manifest, comparison with the plan and portable export instructions.
* [planning/](planning/) records the original design for the proof and manuscript. Proposed files and commands there may be absent from this snapshot.

See [NOTICE.md](NOTICE.md) for attribution and reuse information.
