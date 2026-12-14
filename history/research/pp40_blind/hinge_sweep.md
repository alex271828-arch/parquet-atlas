# Reference sweep over a vertex stratum

Build the existing blind disk engine from the project root and run the controller with a Python interpreter containing z3-solver.

```sh
c++ -std=c++17 -O3 research/pp57_blind/growth/growth.cpp -lsqlite3 -o /tmp/pp-growth
python3 research/pp40_blind/hinge_sweep.py 40 all /tmp/v40-reference --growth /tmp/pp-growth --chunk 1000 --max-chunks 1 --timeout-ms 5000
```

Omitting `--max-chunks` continues through exhaustion. A profile may replace `all`. Its five comma-separated entries are the counts of triangles, rectangles, equiangular pentagons, alternating-angle parallelograms, and trapezoids, respectively. The supported vertex range is 4 through 60. The generator starts only from the marked face words, the specified counts, and the vertex target. Search progress includes every allowed face, closed by its marked map key up to reflection.

The output directory contains the engine frontier and closed marked maps in `growth.sqlite`. Geometric decisions, their exact witnesses where supplied, and the canonical map keys are in `decisions.sqlite`. The controller commits each result separately and updates `snapshot.json` by atomic replacement at the beginning and end of each decision batch. The snapshot distinguishes generator exhaustion, already solved maps, outstanding maps, and unknowns. The combined `complete` flag requires both exhaustion and a decision on every map. Running the same command resumes; `--retry-unknown` reattempts earlier unknowns. A timeout of zero requests an unlimited decision. The ledger records the generator and solver identities and refuses to combine results from different source versions.

The disk growth theorem and pruning conditions are described in the existing [generator documentation](../pp57_blind/growth/README.md). The optional [shared-dihedral build](hinge_growth/README.md) enables additional in-growth pruning when passed `--hinges`. The general sweep uses default regime `all` and passes no regime-specific corona or contact tables. The tetrahedron and six-rectangle cube serve as end-to-end controls. A 30-node pilot at V=40 verifies startup and tests neither time to exhaustion nor the hypothesized speedup from special cores.
