# Parallel census on the five face words

The alphabet consists of triangles, rectangles, equiangular pentagons, the 60°/120° parallelogram $A$, and the 60°/60°/120°/120° trapezoid $Z$. A census entry records a spherical map and the corner labels on each face. Reflections are identified. Edge lengths vary within each face type.

## Running the prototype

From the CRP directory, use the launcher with Python 3.9 or later and a C/C++17 toolchain supporting 128-bit integers. The default counting run uses the local plantri 5.5 source and native metric filter.

```sh
python3 research/parquet_az345_prototype.py build
python3 research/parquet_az345_prototype.py run 10 --workers 4 --shards 16
```

The positional argument is the number of vertices. Workers take disjoint work units as they finish. The launcher checks the identity and totals of each unit and prints one aggregate JSON line. Progress reports give the percentage of work units finished. Workers keep the search in memory and write zero map records or checkpoints in counting mode. An interrupted count can be rerun deterministically. The optional resolution pipeline below streams only the maps requiring further work.

## Candidate-saving run on parquet-compute-01

Service `parquet-az345-census-01` runs `disk-gram` for 4 through 60 vertices with 32 workers and 128 shards per vertex count. From a shell on the machine, follow its progress with

```sh
tail -n 1 -F /opt/parquet-az345/runs/census-01/progress.log
```

`saved` is the cumulative number of candidate records flushed to disk at that report. It includes both `advance` and `deferred`. `saved_at_V` counts those at the current vertex count, and the percentage measures completed shards at that size. Progress updates appear every ten seconds and at changes of vertex count. Each `vNN.candidates` file holds one status-tagged map per line. A `vNN.summary.json` file records completion of that vertex count after every shard has reconciled its saved records with its native counters.

## Two independent generators

The default generator enumerates simple 3-connected spherical maps with faces of size three through five using plantri. It discards hosts with a vertex outside degrees three through five. It assigns rectangles and oriented $A,Z$ words to quadrangles, using the full host automorphism group. Positive angular defect and the support table of 1,039 $Z$ belts reject partial decorations. The `raw`, `angular`, and `metric` modes stop at positive defect, angular admissibility, and exact metric filtering, respectively.

The second generator starts from a marked face. It takes one exposed edge and tries every allowable face on its other side, including every cyclic choice of additional existing boundary vertices. Multiple contacts can split a hole into several disks. Children retain the assigned faces and all vertex identities. This handles an exterior face closing several boundary arcs at once. The generator fixes the root species by the priority $Z,A,5,4,3$. On each closed map it checks all eligible oriented root flags and takes the least breadth-first encoding. Each accepted unmarked map occurs once, including maps with several eligible root faces. An exact check on each archived orbit through eight vertices independently exercises these rules.

| Disk mode | Pruning during growth | At canonical closure |
| --- | --- | --- |
| `disk-raw` | Proper face intersections, simple disk boundaries and positive angular defect | Count |
| `disk-angular` | Also require each partial $Z$ collar to have a completion in the angular table | Count |
| `disk-length` | Also identify equal sides and propagate strict side inequalities | Count |
| `disk-staged` | Same inexpensive length tests | Exact shared lengths and fixed-metric Gram |
| `disk-metric` | Also solve the full positive-length system on open fragments | Same closed-map filter |
| `disk-gram` | In addition to the inexpensive length tests, check fold constraints and parallel directions against the supporting planes | Same closed-map filter |
| `disk-gram-metric` | Also check distances inside groups of edges whose relative lengths are forced | Same closed-map filter |
| `disk-gram-linear` | Also solve linear Gram equations for the unit edge directions | Same closed-map filter |

The exact length solver works over \(\mathbb Q(\sqrt5)\). Homogeneity lets it scale strictly positive real solutions so every length is at least one. Row reduction and a checked phase-I linear program decide feasibility. On a closed map, the Biedl–Lubiw–Spriggs transfer theorem lets the filter use one feasible length vector to test spatial compatibility. A forced-distance or supporting-plane contradiction then excludes the angle-labelled map. Bounded-arithmetic or iteration limits keep the candidate for higher-precision work. An `advance` count measures the input to the realization stage.

The disk traversal counters include all choices of root marking before final canonicalization. Parallel disk workers revisit the short common prefixes used for work splitting. Compare visited nodes at the same shard count.

## Geometry before closure

At a trivalent vertex the three face angles fix every dihedral. At a quadrivalent vertex opposite pairs of rays describe the same spherical diagonal. This transfers a constraint from one edge to its opposite. The C++ test follows the entire chain, checks both ends, and checks whether a closed chain returns to its initial value. The sine of the face angle is the same at both ends of each side on this alphabet. That makes the transfer additive after weighting a dihedral cosine by the sines of its two adjacent face angles. The strict bound on each weighted cosine detects a forced flat edge.

Each face also fixes relations among its unit edge vectors. The inexpensive test identifies parallel directions and checks their consequences at vertices and supporting planes. The full linear test uses the unit norms, the prescribed face angles, and constraints on the dot products of these directions. Both apply to every spatial completion.

For a distance-based test, two edges whose length forms are proportional on the whole nullspace have a fixed length ratio. Within such a group, a common positive rescaling preserves all the Gram tests. The implementation uses the group's edges and the facets entirely supported by them. A four-face regression inside a convex eight-vertex model illustrates why that restriction matters. With one edge normalized to 1, a positive patch length vector forces two vertices to coincide. The convex model separates them by exactly 1/3. Both partial Gram tests preserve the fragment. The coordinate and support checks are in `parquet_az345_check_open_metric.cpp`. The closed-map transfer theorem and its hypotheses appear in [Biedl–Lubiw–Spriggs, Theorem 3](https://cs.uwaterloo.ca/~alubiw/papers/cauchy.pdf#page=8).

The host generator also offers `--mode host-gram`. At a trivalent end of an edge it tabulates the possible weighted dihedral cosines over the remaining choices of quadrangle markings. The sets at the two ends must intersect. This check can reject a marking before either end is completely assigned.

### Ten-vertex comparison

All rows used four local C++ workers and the same sixteen work units. Times are median elapsed seconds over three disk runs. Each row starts with the same five-face alphabet and counts closed maps up to reflection.

| Disk filter | Growth nodes visited | Distinct maps reaching the closed metric filter | Advance to realization | Seconds |
| --- | ---: | ---: | ---: | ---: |
| Cheap lengths | 923,876 | 31,945 | 279 | 0.731 |
| Full length feasibility on open fragments | 923,100 | 31,875 | 279 | 1.113 |
| Folds and parallel directions | 75,514 | 881 | 276 | 0.162 |
| Also fixed-ratio distance Gram | 44,583 | 372 | 276 | 0.293 |
| Also linear direction Gram | 39,297 | 363 | 276 | 1.453 |

The host generator counted 1,012,104 raw maps at this size. Its angular stage retained 34,681, or 11,846 with partial trivalent matching. The latter run took 0.069 seconds through closed-map filtering (median of five runs), leaving 279. The stronger disk tests apply to partially grown topology. Larger searches can have quite different proportions of topology generation, face marking and geometric work.

Each of the three additional exclusions has a ten-face disk certificate inside a thirteen-face candidate. Across four consecutive quadrivalent stars, the dihedral cosine increments by $2/3$ three times and by zero once. The endpoint cosines would differ by exactly 2, although both belong to the open interval $(-1,1)$. This certificate permits arbitrary positive side lengths. To replay the three certificates use `python3 research/parquet_az345_v10_fold_certificates.py`.

## Checking the result

The smaller reference runs include their individual canonical map IDs. The following command checks the two generators against those IDs, the metric verdicts against the independent Python implementation, and the disjointness of three parallel work units. These checks use the project's Python environment.

```sh
python3.10 research/parquet_az345_prototype_check.py tmp/parquet-az345-prototype/bin/hosts \
  --filter-binary tmp/parquet-az345-prototype/bin/hosts-filter \
  --disk-binary tmp/parquet-az345-prototype/bin/disks --disk-through 8 --disk-metric --open-gram --host-hinges
```

Add `--z-controls` to exercise the closed-map filter on 6,156 previously realized types containing $Z$. The counting and verification programs use the same compiled angular table. The archive-to-table check is `python3 research/parquet_az345_export_zrings.py --check`.

## Streaming into the realization stage

```sh
set -o pipefail
AZ345_KEEP=1 AZ345_STREAM_TRAILER=1 tmp/parquet-az345-prototype/bin/hosts-filter -pf5u 8 \
  | python3.10 research/parquet_az345_resolve_stream.py
```

This optional stage needs the project Python dependencies. It accepts a stream from one native process, recomputes metrics at higher precision, applies the exact distance walk, and can fall back to real polynomial feasibility. It verifies the producer's closing record count. `--emit-realized ids` or `--emit-realized maps` exports just the realized types. An `open` result stays available for a longer solve. A coordinate witness certifies convex geometry with the indicated face words. Further tile-refinement requirements need their own certificate.
