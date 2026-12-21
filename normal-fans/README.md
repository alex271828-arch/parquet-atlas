# Parquet Polyhedra and Their Normal Fans

Serge Ferleger · 21 December 2026

**[Read the paper](paper/paper.pdf)** · [AMS-LaTeX source](paper/paper.tex) · [Computer proofs](proofs/) · [Open the PFan Atlas](https://alex271828-arch.github.io/parquet-polyhedra/pfans/) · [Atlas source and data](atlas/)

The proof starts from 60 chamber words. It finds 141 maximal fans outside the four infinite series and uses them to determine 4,803 ordinary cores and 155 exceptional cores. The 46,071 generators of these cores give **53,319,718 types** up to symmetry.

## Follow the proof

1. [Maximal fans](proofs/maximal.md). The search uses the angle restrictions and the large-facet theorem. The notes on [collars](proofs/lib/collars.md) and [spherical geometry](proofs/lib/geometry.md) give the geometric arguments used in the search.
2. [Cores](proofs/cores/README.md). Openings, bevels and vertex truncations account for the 4,958 cores. The [table](proofs/example/fan-counts.csv) gives the counts for each maximal fan.
3. [Generators](proofs/count/). Run the count directly on the included [basis](proofs/example/basis.json.gz), or follow the [instructions](proofs/) to reproduce the enumeration from the beginning.

The proof uses no previous classification or Atlas data. For a check in the other direction, the [Atlas tests](atlas/#offline-packages-and-checks) compare all 4,958 cores and 10,704 fan–core incidences with the output of the proof.

## Explore the examples

* [Core 37 on M131](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M131/C37/1/assembly/3.6). The two selected generators open three of the five contacts. The resulting PP 56 is [type 3.48 in the PP Atlas](https://alex271828-arch.github.io/parquet-polyhedra/icosahedron.html#type-48).
* [Core 2018 on M131](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M131/C2018/1/assembly/5). One generator opens sites 0 and 2 together.
* [Core 958 on M022](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M022/C958/1/assembly/0). Compare the bare core with [the same core after one bevel](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M022/C958/1/assembly/4). The two types lie in different construction families.

For offline use, open [atlas/site/index.html](atlas/site/index.html) in a browser after downloading the files. The [paper directory](paper/) contains the figures and separate PDFs of the main examples.

References [5] and [6] in the paper identify the [proof scripts](https://github.com/alex271828-arch/parquet-atlas/tree/9fe84563cd01b8a154cef1172775b04692944b59/normal-fans/proofs) and [PFan Atlas files](https://github.com/alex271828-arch/parquet-atlas/tree/9fe84563cd01b8a154cef1172775b04692944b59/normal-fans/atlas) at revision `9fe84563cd`.
