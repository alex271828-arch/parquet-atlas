# Star-shaped polyhedra with regular faces

**[Download Sequence](https://github.com/alex271828-arch/parquet-atlas/raw/refs/heads/main/SRP/Sequence.zip)** · [SHA-256](Sequence.zip.sha256) · [Browse the source and data](Sequence/) · [Programs by section](Sequence/SCRIPT_INDEX.md)

Sequence is the computational package for Serge Ferleger’s *The classification of star-shaped polyhedra with regular faces*. Its four stages are Census, Filter, Universal Swift and Coordinates.

The nine passes yield 353 realized maps and 1,446 proper classes, counting the two hands of a chiral pair separately. The Atlas places the 18 prism and antiprism representatives in two infinite families. Its finite catalogue has 335 maps and 1,428 proper classes, or 1,176 up to reflection.

## Using the deposit

Extract the ZIP and open `Sequence/output/atlas-1.62/SRP Atlas.html` locally to explore the catalogue. The algebraic coordinate tables are in `Sequence/output/swift-coordinates/all-002/coordinates.html`. Both viewers work offline.

From the extracted `Sequence` directory, run these checks with Python 3.10 or later.

```sh
python3 -B tools/check_sources.py
python3 -B tools/records.py check
python3 -B software/atlas-1.62/check_atlas.py
```

[Installation](Sequence/README.md) · [Reproduction guide](Sequence/REPRODUCE.md) · [Verification record](Sequence/VERIFICATION.md) · [Independent mathematical checks](Sequence/research/README.md)
