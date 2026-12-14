# In-growth spherical-link pruning

Build the generic disk engine with the optional shared-dihedral code. The runtime switch selects it for a fresh or matching checkpoint.

```sh
c++ -O3 -std=c++17 -DPP_SHARED_HINGES research/pp57_blind/growth/growth.cpp -lsqlite3 -o /tmp/pp-growth-hinges
python3 research/pp40_blind/hinge_sweep.py 40 all /tmp/v40-hinges --growth /tmp/pp-growth-hinges --hinges --chunk 5000 --max-chunks 1
```

A standalone copy on `-01` is `/var/tmp/pp40-blind/hinge-growth/growth-hinges`. Its V6 control produced the same 2,332 disk expansions and ten surviving marked maps.

The same binary supports the baseline run by omitting `--hinges`. The database records the pruning identity. The sweep also records the generator binary, controller, geometric solver and edge-length solver digests, the Z3 version, and whether shared-dihedral pruning was enabled.

At a closed vertex, intersect the incident cone with the unit sphere. The edge dihedral is shared by its two endpoint links. For consecutive known face angles a and b around an edge, the spherical cosine law gives the cosine of the chord between the neighboring rays as cos(a) cos(b) + sin(a) sin(b) cos(interior dihedral). A three-valent vertex fixes this value; at a four-valent vertex the opposite edges supply two expressions for the same chord. In all link degrees, a chain of the remaining rays bounds the possible chord by spherical triangle inequalities. The rational interval implementation stores the resulting dihedral-cosine interval rounded outward to millionths.

Each exterior dihedral is then assigned to one of 24 closed cells from zero to pi. For adjacent dihedrals we reuse the project's certified spherical-link projection computation, including its determinant signs enforcing convex orientation. For opposite pairs at a four-valent vertex we retain cell pairs with overlapping enclosures for the common chord. The tables are generated from the four allowed corner angles and positive angular defect, at 128-bit Arb precision. The compiled version covers 148 cyclic words with specified start and 164 distinct transition tables. Six sweeps intersect necessary cell images. The filter rejects only empty domains. A partial disk contributes constraints at fully closed vertices. When no two such vertices share an edge, it skips the test.

Regenerate the header with Python and python-flint:

```sh
python3 research/pp40_blind/hinge_growth/make_tables.py research/pp40_blind/hinge_growth/tables.hpp
```

The benchmarks in `output/pp40-blind/hinge-growth` cover exhaustive V6 and V7 searches, bounded V40 searches, and a matched V40 subtree test. The file `v40-sample.json` contains all 35 frozen parent disks and the selection seed. To repeat the matched test, build the sampler and pass it the stored disks, one per line.

```sh
c++ -O3 -std=c++17 -DPP_SHARED_HINGES research/pp40_blind/hinge_growth/compare.cpp -lsqlite3 -o /tmp/pp-compare-hinges
python3 -c "import json; print('\n'.join(h for _, h in json.load(open('output/pp40-blind/hinge-growth/v40-sample.json'))['sample']))" | /tmp/pp-compare-hinges 40 120
```

At V7 the full search dropped from 82,271 to 31,145 disks, and the independent closed-map solver excluded all 278 closed maps removed. At V40 both variants reached the cap on 34 of the 35 sampled disks and exhausted the same remaining disk. The 464 local rejections accompanied a single-core CPU increase from 12.54 to 13.14 seconds on that sample. Full-stratum time remains unmeasured.
