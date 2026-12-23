# Verification record

The package was tested on Apple silicon with Python 3.10.2. The [requirements](requirements.txt) install in a clean virtual environment. The FLINT adapter loaded with matching version 3.6.0 headers. The 616 Swift source hashes matched, including the archived launcher and the external Z3 5.3.1.0 Python bindings.

| Scope | Result |
|---|---|
| Source inventory | All 48 project files named in the text and the independent icosahedron check identified in a comment are present. |
| Regression suites | 18 Census, 34 Filter, 6 Universal Swift, 18 Coordinates and 9 Atlas tests passed. |
| Pass 3 from scratch | The FDE catalogue matched byte for byte. The solver settled all 11 maps and the audit verified 17 proper classes. |
| Reference records | All nine Census receipts, 27 Filter survivor lists, 8,955 Swift input and result pairs, minimum hinge markings, coverage counts and status totals passed the consistency tests. |
| Selected replays | The six [sample cases](REPRODUCE.md) matched, covering all four seed counts and both one-seed methods. |
| Coordinate regeneration | The 1,446 regenerated presentations agreed with the archived Atlas in frame, constants and labelled vertices. The independent 384-bit audit reproduced the [report](output/swift-coordinates/all-002/audit.json). |
| Volumes | All 1,446 newly computed [volumes](output/swift-coordinates/all-002/volumes.json) agreed with the Atlas to the displayed precision. |
| Catalogue | The numerical checks reproduced 252 mirror pairs and 2,713 finite cuts with their pieces, plus the three octahedral cuts among the family representatives. |
| Sections 2 and 3 | The ten icosahedral frameworks and the large-face checks passed. The latter examined 314,302 intervals. |
| Sections 9–11 | Catalogue, symmetry, variance and all five four-dimensional checks passed. The 1,176 field degrees and 1,446 signature records reproduced their reference CSV files byte for byte. |

The full nine-pass Census, Filter and Swift calculations are represented by their original records. The checks above do not constitute a second exhaustive search. The [reproduction guide](REPRODUCE.md) gives the commands for a new search.
