# Joining disks on the five-face alphabet

The benchmark uses triangles, rectangles, equiangular pentagons, and the two quadrilateral face words A and Z. A candidate is an embedded sphere map with a cyclic angle label on every face that advances past the existing census filters. Candidate counts are up to isomorphism including reflection. Geometric realization remains a separate stage.

## How many shifts does one pair contribute?

Two disks with an oriented rim of length $r$ have $r$ ways to match the first vertex and then follow the cyclic order. Our disk library stores one representative up to reflection. The unrestricted count tries both relative orientations, giving $2r$ positions before disk automorphisms. An overall reflection reverses both disks simultaneously. The relative reversal of one asymmetric disk can therefore give a different map.

For a ten-vertex sphere and a ten-edge rim, the library contains 18,551 disks. Choosing an unordered pair with repetition gives 172,079,076 pairs. At ten shifts per pair that is 1,720,790,760 positions. Counting both relative orientations gives 3,441,581,520. These numbers are obtained from library sizes without visiting the positions individually.

We call a rim balanced when its two disks differ by at most one in total vertices, counting the rim vertices on both sides. The counts below sum over every balanced rim length on a sphere with $V$ vertices. For a rim of length $r$, the two disk sizes sum to $V+r$.

| $V$ | Unordered disk pairs | Shifts with chosen orientations | Positions with both relative orientations |
|---:|---:|---:|---:|
| 8 | 497,538 | 3,732,769 | 7,465,538 |
| 9 | 13,214,186 | 110,675,148 | 221,350,296 |
| 10 | 366,595,959 | 3,419,367,848 | 6,838,735,696 |
| 11 | 10,436,047,705 | 106,943,001,428 | 213,886,002,856 |
| 12 | 302,498,405,625 | 3,384,300,330,665 | 6,768,600,661,330 |

At 10 vertices the unrestricted forward join leaves 20,016,391 marked alignments after angle tests, disk symmetries and face-contact tests. Forced equalities and strict inequalities among rim lengths reduce these to 5,005,665, representing 203,972 distinct whole maps. Of those, 881 survive the closed angular and preliminary length tests and 276 advance to realization. All 276 canonical IDs agree with the original census. All-rim materialization was run through $V=10$. The larger unrestricted totals in the table come from exact library counts.

## Measuring reuse while growing disks

Disk weight is the sum of face sizes minus two **per face**. It is additive under gluing along an arc. The following run caps each disk at ten vertices, including the rim. Each size-eligible arc alignment has already been quotiented by disk automorphisms, exchanging halves, and reading the seam backwards. Local compatibility checks angle and degree capacity along the arc. Cutting the retained parents back open gives an independent count of their inequivalent separating arcs.

| Weight | Retained disks | Size-eligible arc alignments | Locally compatible | Inequivalent cuts in retained disks |
|---:|---:|---:|---:|---:|
| 5 | 178 | 942 | 466 | 428 |
| 6 | 1,005 | 7,960 | 3,563 | 3,106 |
| 7 | 5,022 | 68,977 | 25,940 | 20,460 |
| 8 | 27,489 | 538,257 | 177,682 | 134,047 |
| 9 | 52,384 | 3,372,801 | 703,011 | 396,335 |

The retained weight-nine disks admit 7.6 distinct decompositions on average. At the final closed-map stage, independent cutting of the 276 ten-vertex candidates found 68,769 inequivalent ways to mark a balanced seam among them.

## Fixing the seam before choosing the two disks

We used plantri to enumerate the underlying simple 3-connected sphere maps with face sizes and vertex degrees from three through five. On each numbered representative we chose the first shortest balanced simple edge cycle. Its two sides and the vertex correspondence along their boundary are now fixed. Each side was assigned the allowed face words and filtered independently. We combined surviving assignments at that single correspondence, applied the closed-map tests, and removed duplicates under the whole-map automorphisms.

This preserves every decoration of a chosen host that passes the census gates, provided its restrictions pass the necessary disk tests. Every host in the tested strata had a balanced cycle. Shortest-seam tie breaking affects the work per host, and any one choice suffices. Candidate sets with verdicts were independently compared to the face-at-a-time generator.

| $V$ | Underlying maps | Fixed pairs after disk filters | Positive curvature on seam | Distinct candidates | Fixed-seam CPU seconds | Face-at-a-time wall seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 7,151 | 388,691 | 60,610 | 276 | 0.53 | 0.43 |
| 11 | 55,258 | 1,469,538 | 127,425 | 671 | 5.07 | 2.02 |
| 12 | 441,270 | 8,080,021 | 447,616 | 2,345 | 56.71 | 9.28 |

Timings are local single-process observations. The fixed-seam CPU time includes host generation and the complete forward search. Face-at-a-time wall time measures one native shard. The canonical ID and verdict comparisons gave zero differences in every row. At ten vertices a second implementation looked up precomputed labelled disks by their underlying rim-rooted map. It reproduced each per-rim pair subtotal exactly. Only 2,411 distinct rim-rooted disk topologies were queried, and one host alone contributed 149,769 of the 388,691 pairs.

## Reproduction

From the project root, the following count-only run builds the disk library in memory and writes one small summary per weight. Use any output directory you own for the binaries and logs.

```sh
bench=$(mktemp -d)
c++ -O3 -std=c++17 research/parquet_az345_join_library.cpp -o "$bench/library"
"$bench/library" 11 12 - > "$bench/library.log"
python3 research/parquet_az345_join_counts.py 12 < "$bench/library.log"
```

To reproduce the partial-arc and whole-rim forward counts at ten vertices, export the small disk files into a fresh subdirectory.

```sh
"$bench/library" 9 10 "$bench/disks"
c++ -O3 -std=c++17 research/parquet_az345_join_arcs.cpp -o "$bench/arcs"
c++ -O3 -std=c++17 research/parquet_az345_rim_join.cpp -o "$bench/rims"
cat "$bench"/disks/*.disks | "$bench/arcs" 9 10
cat "$bench"/disks/*.disks | "$bench/rims" 10 6000000 --min-v 10 --length-index
```

For the fixed-seam experiment and independent candidate comparison, use the project's native build and its Python environment.

```sh
python3 research/parquet_az345_prototype.py build
bin=tmp/parquet-az345-prototype/bin
c++ -O3 -std=c++17 research/parquet_az345_join_outer_exception.cpp "$bin/plantri.o" -o "$bench/fixed"
for v in 10 11 12; do
    AZ345_MIN_RIM=3 AZ345_KEEP=1 "$bench/fixed" -pf5u "$v" > "$bench/$v.fixed"
    AZ345_KEEP=1 "$bin/disks" "$v" 0 1 gram > "$bench/$v.direct"
    python3.10 research/parquet_az345_join_outer_compare.py "$bench/$v.fixed" "$bench/$v.direct"
done
```
