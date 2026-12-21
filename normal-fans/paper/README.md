# Parquet Polyhedra and Their Normal Fans

The [illustrated article](paper.pdf) uses the same 4,958 cores and site numbers as the [PFan Atlas](https://alex271828-arch.github.io/parquet-polyhedra/pfans/). From 141 maximal normal fans the proof obtains 4,803 ordinary cores and 155 exceptional cores. Their 46,071 generators yield 53,319,718 types outside the four infinite series.

## Reading the paper

The introduction and the five contacts of core 37 occupy pages 1–3. The contents and the planar polygon plate are on page 4. The cube example on page 8 illustrates the two readings of a fan. The prism on page 9 shows how to test two neighbouring chambers of a collar. Lemma 3.2 on page 10 states the large-facet theorem from *Parquet Polyhedra* and identifies the proof used.

* [Section 1](section-1.pdf) gives the planar argument and an enlarged plate. Its separate source is [section-1.tex](section-1.tex).
* [Section 5](section-5.pdf) reproduces pages 13–19. §§5.1–5.2 introduce openings, bevels and truncations and determine the core of a given fan. §§5.3–5.4 enumerate the intermediate tilings, recover them from the marked cores and count the ordinary cores. §5.5 shows two parquet polyhedra and their Minkowski average in Figure 11. The shortening argument on page 19 rules out a dissection of either rim of the average.
* [Section 6](section-6.pdf) reproduces pages 20–22. The three examples are the five contacts of core 37, the four openings of core 2018 and the two pole cuts of core 4. The [core notes](../proofs/cores/README.md#reproducing-the-examples-in-62) show how to check them.
* [Sections 7 and 8](sections-7-8.pdf) reproduce pages 23–24. The screenshot shows PP 56 in the PFan Atlas, the same type as [3.48 in the PP Atlas](https://alex271828-arch.github.io/parquet-polyhedra/icosahedron.html#type-48). Core 958 illustrates how one core can give types in two construction families. The final table links to each of the [thirteen families](https://alex271828-arch.github.io/parquet-polyhedra/classification.html).

## Building the article

Run `tectonic paper.tex` from this directory. The [AMS-LaTeX source](paper.tex) uses editable TikZ drawings in [figures.tex](figures.tex), [polygons.tex](polygons.tex), [reductions.tex](reductions.tex), [cores.tex](cores.tex), [erasures.tex](erasures.tex) and [mixed.tex](mixed.tex). Keep the included [PFan Atlas screenshot](pfan-37.png) beside the source. To reproduce Figure 15 in the 4,958-core edition, open [core 37 on M131](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M131/C37/1/assembly/3.6). All illustrations needed for compilation are included.

## Computations

The published [proof scripts](https://github.com/alex271828-arch/parquet-atlas/tree/9fe84563cd01b8a154cef1172775b04692944b59/normal-fans/proofs) and [PFan Atlas files](https://github.com/alex271828-arch/parquet-atlas/tree/9fe84563cd01b8a154cef1172775b04692944b59/normal-fans/atlas) are the versions cited in references [5] and [6].

The [proof scripts and run instructions](../proofs/README.md) include the geometric notes on [exceptional facets and four caps](../proofs/lib/collars.md) and the [sixty-word search](../proofs/lib/geometry.md). The enumeration starts from the angle restrictions. It uses neither the earlier classification nor Atlas data.

The [log](../proofs/example/cores.log) gives the counts by kind. The [per-fan lists](../proofs/example/host-cores.json) record the 10,704 incidences of cores with maximal fans. The [per-fan table](../proofs/example/fan-counts.csv) relates search labels to Atlas labels.
