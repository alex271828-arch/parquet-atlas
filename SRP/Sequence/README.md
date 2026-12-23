# Sequence

Software and reference data for *The classification of star-shaped polyhedra with regular faces* by Serge Ferleger.

[Programs by section](SCRIPT_INDEX.md) · [Research checks](research/README.md) · [Atlas](output/atlas-1.62/SRP%20Atlas.html) · [Coordinate tables](output/swift-coordinates/all-002/coordinates.html) · [Provenance](provenance/README.md) · [Verification record](VERIFICATION.md)

**Census → Filter → Universal Swift → Coordinates**

The nine finite passes count maps up to combinatorial isomorphism. Each geometric realization has unit edges. Proper classes identify translations and rotations and count chiral hands separately.

| Step | Reference result |
|---|---:|
| [Census](software/census-2.0/README.md) | 4,581,607 maps |
| [Filter](software/filter-2.1/README.md) after F, FE and FDE | 162,418 → 20,245 → 8,955 |
| [Universal Swift](software/universal-swift/README.md) | 8,602 EMPTY, 353 COMPLETE, 0 OPEN, 0 errors |
| [Coordinates](software/swift-coordinates/README.md) | 1,446 proper classes, 36,188 vertices |
| [Finite Atlas](software/atlas-1.62/README.md) | 335 maps, 1,428 proper classes, 1,176 up to reflection |

The last line sets aside 18 representatives of the infinite prism and antiprism families. The archived Atlas predates one extra EMPTY decision. All 1,446 positive records and their coordinate tables agree. The [identifier table](output/atlas-1.62/identifiers.csv) translates between Atlas and solver identifiers. Match maps by `candidate_id` and realizations by the additional `swift_id`.

## Read and check the results

Open the HTML files locally in a browser. From this directory, Python 3.10 or later can check the distribution, the nine pass totals and the Atlas correspondence using only its standard library.

```sh
python3 -B tools/check_sources.py
python3 -B tools/records.py check
python3 -B software/atlas-1.62/check_atlas.py
```

These checks verify file hashes, stage counts, survivor identities, hinge markings, certificate accounting and coordinate correspondence. Repeating the mathematical computations requires the environment below. The [reproduction guide](REPRODUCE.md) covers a single decision, all nine passes and the independent coordinate audit.

## Set up the computation

Use a 64-bit macOS or Linux system with Python 3.10–3.12, system `sort`, a C compiler and a C++17 compiler with signed 128-bit integers. Use ordinary IEEE arithmetic and keep Python assertions enabled. The reference installation uses Python 3.10. The pinned wheels include the FLINT and Z3 shared libraries. For exact root conversion also install **FLINT 3.6.0 development headers** and the corresponding GMP and MPFR headers. The reader looks for `flint/qqbar.h` below `/opt/homebrew/include`, `/usr/local/include` or `/usr/include` and checks the header version against the loaded library. On macOS use the command line developer tools.

```sh
python3.10 -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary=:all: -r requirements.txt
python -B tools/check_runtime.py
```

Keep the environment active for the remaining commands. The launchers select it automatically when installed at `.venv`. Native kernels compile on first use. No network connection or remote host is needed for local computation after installation.

## A small complete calculation

```sh
./tools/smoke.sh work/triangles
```

This runs pass 3 from Census through Coordinates with two workers. It compares the FDE file byte for byte with the reference, solves all 11 maps, checks the 17 coordinate tables and replays a stored decision. Choose a fresh destination on each invocation. Set `JOBS` to change the worker count.

## Contents

- [SCRIPT_INDEX.md](SCRIPT_INDEX.md) and [paper-scripts.csv](paper-scripts.csv) locate the programs named in the manuscript.
- [software/](software/) contains all four stages, their shared code, the local and optional distributed Filter wrapper, and the Atlas calculations.
- [research/](research/) contains the separate mathematical checks, including the distance fields, signatures and four-dimensional examples.
- [output/](output/) contains the Census receipts, all three Filter survivor lists for every pass, all Swift decisions, algebraic coordinates and the offline Atlas.
- [tools/](tools/) contains the distribution checks and the small example. Write new calculations under `work/`, leaving the reference files intact.
