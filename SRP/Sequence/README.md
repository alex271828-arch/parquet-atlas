# Sequence 1.2

Software and reference calculations for *The classification of star-shaped polyhedra with regular faces* by Serge Ferleger.

[Programs by section](SCRIPT_INDEX.md) · [Reproduce the calculation](REPRODUCE.md) · [Verification record](VERIFICATION.md) · [Research checks](research/README.md) · [Atlas and volumes](atlas/README.md)

## The classification

Sequence searches nine finite passes, one for each largest face size from 3 through 11. Each realization has unit edges. Proper congruence identifies rotations and translations, so a chiral pair contributes two proper classes.

| Stage | Command | Reference result |
| --- | --- | --- |
| [Census](srp/census/README.md) | [`census`](census) | 4,581,607 candidate maps |
| [Filter](srp/filter/README.md) | [`filter`](filter) | 162,417 after F, 20,244 after FE, 8,955 after FDE |
| [Universal Swift](srp/swift/swift.py) | [`universal-swift`](universal-swift) | 8,602 EMPTY and 353 COMPLETE, with no open cases or errors |
| [Coordinates](srp/coordinates/README.md) | [`swift-coordinates`](swift-coordinates) | 1,446 algebraic tables, 36,188 vertices |

Eighteen of the realized maps represent the infinite families of prisms and antiprisms. Setting these aside leaves **335 maps, 1,428 proper classes and 1,176 classes up to reflection**.

## Browse the results

Download the directory and open the [coordinate viewer](output/coordinates/coordinates.html) or the [SRP Atlas](output/atlas-1.62/SRP%20Atlas.html) in a local browser. Both work offline. The [coordinate tables](output/coordinates/coordinates.json) and [volumes](output/coordinates/volumes.json) are also available as JSON.

Atlas 1.62 retains its original labels and counts 8,954 decisions. Sequence 1.2 has one additional EMPTY map. The realized maps and all 1,446 tables agree. The [identifier table](output/atlas-1.62/identifiers.csv) links the two by `candidate_id` and `swift_id`.

## Check the package

Run these commands from the directory containing the four executables. They use only the Python standard library.

```sh
python3 -B tools/check_sources.py
python3 -B tools/records.py
python3 -B atlas/check_atlas.py --volumes output/coordinates/volumes.json
```

The first checks the distribution hashes and the [script index](paper-scripts.csv). The second checks the receipts, survivor lists, hinge markings, decision records and coordinate data. The third compares the Atlas entries with these results. To repeat the mathematical computations, follow the [reproduction guide](REPRODUCE.md).

## Installation

Use Python 3.10 on a 64-bit Unix system with `sort`, a C compiler and a C++17 compiler supporting signed 128-bit integers. Keep Python assertions enabled. Coordinates needs the **FLINT 3.6.0 development headers** matching the library supplied by python-flint 0.9.0, together with GMP and MPFR headers. Set `FLINT_INCLUDE` to the directory containing `flint/qqbar.h` if it is outside the usual include directories. On macOS install the Command Line Tools.

```sh
python3.10 -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary :all: -r requirements-paper.txt
python -B -m unittest discover -s tests
python -B -m unittest discover -s atlas
```

[requirements-paper.txt](requirements-paper.txt) adds Shapely for the catalogue checks to the six packages in [requirements.txt](requirements.txt). For the four stages alone use the latter. Native kernels compile on first use. All computations run locally after installation.

The four stages in [srp/](srp/) operate without the reference data or auxiliary scripts. The [Atlas programs](atlas/) and [paper checks](research/) use the coordinate and Atlas data. [tools/](tools/) contains the distribution checks and the reader for the compact reference records.
