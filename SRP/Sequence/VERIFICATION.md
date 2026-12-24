# Verification of Sequence 1.2

## The reference calculation

The four launchers, all source files in [srp/](srp/) and the [tests](tests/) match the snapshot used for the full nine-pass calculation. The calculation used 100 workers across two arm64 Macs and two x86-64 Linux hosts for the distributed stages. Coordinates ran locally with ten workers. The [Census manifest](output/census/run.json) records the compiler and runtime versions. The [Filter selection](output/filter/selection.json) records the test orders and binds the inputs to the Census receipts. Their internal stage version numbers are independent of the Sequence release number.

| Pass | Census | F | FE | FDE | EMPTY | COMPLETE | Proper classes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 17 | 17 | 17 | 17 | 0 | 17 | 116 |
| 9 | 10 | 10 | 10 | 10 | 0 | 10 | 41 |
| 7 | 6 | 6 | 6 | 6 | 0 | 6 | 16 |
| 10 | 39,209 | 88 | 48 | 48 | 0 | 48 | 169 |
| 8 | 28,053 | 345 | 19 | 19 | 0 | 19 | 47 |
| 6 | 2,094,307 | 22,228 | 250 | 82 | 61 | 21 | 31 |
| 5 | 2,417,581 | 139,076 | 19,638 | 8,571 | 8,423 | 148 | 841 |
| 4 | 2,413 | 636 | 245 | 191 | 118 | 73 | 168 |
| 3 | 11 | 11 | 11 | 11 | 0 | 11 | 17 |
| All | 4,581,607 | 162,417 | 20,244 | 8,955 | 8,602 | 353 | 1,446 |

Each rejection in Table 2 of the paper is counted at its first successful test. The three stages excluded 4,419,190, 142,173 and 11,289 maps. The counts by test are in the reasons field of each [stage report](output/filter/pass-05/5FDE.json). The [Swift summary](output/swift/summary.json) also gives the counts by minimum seed number in Table 4. Every final map was settled.

The [coordinate export](output/coordinates/summary.json) has 1,364 tables from individual Swift roots, 75 from exact recognition in isolated systems and seven with jointly isolated parameters. Together they cover 36,188 labelled vertices. The [384-bit audit](output/coordinates/audit.json) checked 74,221 unit edges, all 563,244 labelled vertex pairs and 1,446 orientations.

## Distribution checks

The [reproduction guide](REPRODUCE.md) separates inspection of the stored proof records from a fresh mathematical calculation. Record checks validate the data passed between stages. Verifying all exclusions from scratch requires the full enumeration and filter computations. Replay shares mathematical routines with the original search.

| Check | Coverage |
| --- | --- |
| [Paper index](SCRIPT_INDEX.md) | 54 references to project programs, covering 45 distinct files in Sections 2–11. The introduction mentions plantri as an alternative, and Sequence uses its own map generator. |
| Installation | Python 3.10.2 on Apple silicon, matching FLINT 3.6.0 headers, isolated virtual environment, new compiler cache. All 100 Sequence and nine Atlas tests passed. |
| [Record reader](tools/records.py) | The input and decision for every one of the 8,955 maps and all 1,446 individual tables were recovered byte for byte. The checker recomputed the minimum hinge markings and verified the coverage counts. |
| Pass 3 from scratch | All four commands ran from a clean extraction. The FDE list and 17 coordinate tables matched the reference byte for byte. All 11 decisions matched on replay. |
| [Swift sample](REPRODUCE.md#sample-replays) | A COMPLETE and an EMPTY decision matched for each search method. The J85 map also matched. |
| Coordinate audit | Repeating the audit on the restored tables reproduced the full [audit report](output/coordinates/audit.json) byte for byte. |
| [Atlas checks](atlas/README.md) | All 1,446 volumes reproduced byte for byte. The numerical checks recovered 252 mirror pairs and 2,713 finite cuts, plus three equators of the octahedron. |
| [Research checks](research/README.md) | The ten checks include the icosahedral frameworks, the 314,302 collar intervals and the five four-dimensional maxima. The 1,176 field degrees and 1,446 signatures matched the supplied CSV files byte for byte. |

## Manuscript correspondence

The [script list](paper-scripts.csv) follows the revised *The classification of star-shaped polyhedra with regular faces*. The manuscript is distributed separately. To compare the index with a local copy, pass its LaTeX source to the distribution checker.

```sh
python3 -B tools/check_sources.py --paper /path/to/srp_classification.tex
```

SHA-256 of the version checked for this distribution

```text
b2fd58018d51d1d82403e02c4802a78a820f5bf509a6a3b114e012b1a78f4d09  srp_classification.tex
bf4721fa05af094e105fe9e2dd476a36b4d1b0ce28a68d2919a40a7df93d2fd8  srp_classification.pdf
```
