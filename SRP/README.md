# Star-shaped polyhedra with regular faces

**[The classification of star-shaped polyhedra with regular faces (PDF)](paper/srp-classification.pdf)** · [SRP Atlas](https://alex271828-arch.github.io/parquet-polyhedra/srp/)

**[Download Sequence 1.2](https://github.com/alex271828-arch/parquet-atlas/raw/refs/heads/main/SRP/Sequence-1.2.zip)** · [SHA-256](Sequence-1.2.zip.sha256) · [Browse the source and data](Sequence/) · [Programs by section](Sequence/SCRIPT_INDEX.md)

Sequence is the computational package for Serge Ferleger’s *The classification of star-shaped polyhedra with regular faces*. The four stages are Census, Filter, Universal Swift and Coordinates.

The nine passes give 353 realized maps and 1,446 classes up to proper congruence. Setting aside 18 representatives of the two infinite families of prisms and antiprisms leaves 335 maps, 1,428 proper classes and 1,176 classes up to reflection.

## Explore the catalogue

Extract the ZIP and open these files locally in a browser. Both work offline.

- `Sequence/output/atlas-1.62/SRP Atlas.html` displays the polyhedra.
- `Sequence/output/coordinates/coordinates.html` gives the exact unit-edge coordinates.

The [Atlas guide](Sequence/atlas/README.md) explains how the original display identifiers correspond to this run. See the [installation instructions](Sequence/README.md), [reproduction guide](Sequence/REPRODUCE.md), [verification record](Sequence/VERIFICATION.md) and [additional mathematical checks](Sequence/research/README.md).

## Verify the download

From the extracted `Sequence` directory, run these commands with Python 3.10 or later.

```sh
python3 -B tools/check_sources.py
python3 -B tools/records.py
python3 -B atlas/check_atlas.py --volumes output/coordinates/volumes.json
```
