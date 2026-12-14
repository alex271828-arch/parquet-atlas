# Replaying the V=58 angular and geometric screens

The inputs are the project P and Z collar archives, including their register of previously closed cases. The separate catalogue audit covers those closed cases. Here P denotes an equiangular pentagon and R denotes a square-angle quadrilateral.

For either contact pattern run the following from the project root with python-flint, NumPy, SciPy, SymPy and NetworkX installed. Change `edge` to `separated` for two point contacts. Give the replay a fresh output directory. An existing production table can be audited with the standard library alone.

```sh
python3 research/pp58_exhaust/rows/replay.py edge /tmp/pp58-edge --workers 4
python3 research/pp58_exhaust/rows/replay.py edge output/pp58-exhaust/rows/edge --audit-only
```

The reference host searches use `pentagons.gz` after the three default stages. On `-01` this gave 2,511 rows for the shared-edge pattern and 14,859 for the separated pattern. Each reference input has its own `host-input-receipt.json` in the corresponding output directory. Use `--through mutual` to include further optional Z geometry screens.

## Contact patterns

Curvatures at a corner with zero, one, two, or three pentagons have respective least positive values 30, 12, 24, and 36 degrees. Each larger value differs from its least by a multiple of 30. Four pentagons exceed the full angle. The surplus over 58 times 12 degrees is 24 degrees, so there must be two double corners or one triple corner. In the triple case the cyclic angle word would be 5,5,5. Each incident edge then has a second double-or-triple endpoint, contradicting the assumption of a unique multiple corner.

If the two pentagons at a double corner lie consecutively in the link, they share a side. Both endpoints must be the two exceptional corners and the same two pentagons are incident there. Otherwise the two double links alternate, each with cyclic word 5,3,5,3. In this case a single pentagon is allowed to contain both double corners. Two distinct pentagons cannot both contain both corners unless they share their joining edge.

## Local tests

The initial angular screen selects all open P rings with the required curvature and contact pattern. Every cyclic Z marking compatible with the residual project Z frontier is available. Each incident face is read with its complete angular word at each vertex. Reversing an edge determines the two marked stars on the other side. At most two double corners can occur on any one polygon.

The first corona pass requires an entire compatible neighborhood around every face and mutual support across every edge. Then the complete P marking is registered in its H, U or Q interval chart. The visible rim sectors must admit the indicated full marked vertex stars and compatible dihedral angles. A P containing both double corners may admit only ordinary stars on its exterior rim. No exterior corner of a face in the corona can coincide with an interior corner of the central pentagon, since two convex facets intersect in at most a vertex or a common edge. All allowed stars remain available on the exterior rim of any other P.

The Z screen registers every P visible around a given Z in a common Z cell, matches the marked rim stars, subdivides the surviving chart boxes three times, then registers secondary Z neighborhoods by shared-face normal Gram entries. A final reverse registration requires the Zs visible around a P to fit one P chart cell. The Q case passes this last screen conservatively. Every retained box is a possible interval enclosure.

The Z rim test permits two symbolic exterior corners to denote the same physical vertex. If they do, their cyclic star types must agree and the corresponding visible face sectors must fit in disjoint slots. Two distinct corners of the same visible face cannot coincide. Any set of three symbolic double corners therefore needs at least one pair that passes these necessary alias tests.

The replay prints the cardinalities of the angular, first corona, P geometry, Z geometry, and mutual-registration tables, together with their normalized SHA-256 digests. The digests cover the ordered station and face arrays and ignore gzip timestamps.
