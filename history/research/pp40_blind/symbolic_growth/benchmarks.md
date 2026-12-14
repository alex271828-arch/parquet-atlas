# Blind projection benchmarks

The reference enumerates the original neighbor-first marked tree. The symbolic branch uses the same geometric picker and grows one shared seven-way variable per quadrilateral. Both enable the spherical hinge test. For every open state at a fixed depth, the benchmark records ordered vertex incidences, face sizes, the current focus and every complementary cycle. The projected histories keep all these data while erasing the angular words. The sorted output tables are reversible byte encodings. On projection we pool the bitwise angular marginals of every marked representative of each history.

From the project root:

```sh
src=research/pp40_blind/symbolic_growth
w=output/pp40-blind/symbolic-growth
c++ -O3 -std=c++17 "$src/layer_bench.cpp" -lsqlite3 -o /tmp/layer-marked
c++ -O3 -std=c++17 -DBENCH_SYMBOLIC "$src/layer_bench.cpp" -lsqlite3 -o /tmp/layer-symbolic
for mode in marked symbolic; do
  for stage in main six seven-triangle; do
    python3 "$src/bench_batch.py" "/tmp/layer-$mode" "$w/bench/$mode" "$stage" --workers 2
  done
done
python3 "$src/bench_report.py" "$w/bench" "$w/comparison.json"
```

The depth-six test exhausts the whole layer in three disjoint parts. Open states are partitioned by deterministic index of the second face, separately in each engine. Their projections are united across all parts before comparison. CPU seconds add across the disjoint runs; CPU timing starts after constructing the shared angular data and roots and excludes export/compression. The seven-face test fixes only the second face to be a triangle adjoining the initial pentagon; it exhausts that entire branch. The separate capped runs are deterministic DFS prefixes, and neither exhausts unrestricted V=40. All tests received the vertex count, five face words, budgets and options, with no PP examples or census.

Each canonical closed-key set at V=4 through 7 is compared directly after marking all terminal symbolic topologies. A marginal comparison at an open topology checks each quadrilateral's allowed angular words. Inclusion of all reference option bits in these marginals does not on its own prove equality of all correlated joint assignments. The separate closed-key tests check complete assignments. Source hashes for the symbolic test are stored beside the compressed rows.

The independent tube controls start from an eight-level pentagonal tube. Each accepted slide moves the endpoint of an edge across another edge of one face into the neighboring face. Proper face intersections, degree and face-size ranges, two-sided embedding and the vertex count are preserved. A fixed-seed walk favors the stated necessary angle budgets; the resulting examples form a constructed sample rather than a uniform survey. To regenerate, run `python3 "$src/tube_cases.py" "$w/tube-cases.jsonl" --epochs 140`. The generator never calls the resolver. It deduplicates both orientations by canonical dart traversal.

For the complete one-slide neighborhood, run the commands below from the project root. The first program tries both boundary directions at every corner of every source face. It retains slides with vertex degrees and face sizes in 3–5 and proper face intersections. The canonical dart code uses only incidences and face arities, takes the minimum over the two global orientations, and compares the full byte strings before assigning identifiers. The same local curvature tests used on the frozen sources select the exported maps. Each eligible topology includes one replayable source and move; all source/move incidences are in the compressed move ledger.

```sh
src=research/pp40_blind/symbolic_growth
w=output/pp40-blind/symbolic-growth
python3 "$src/tube_neighbors.py" "$w/tube-cases.jsonl" "$w/tube-slides" --workers 2
python3 "$src/check_tube_slides.py" "$w/tube-cases.jsonl" "$w/tube-slides"
```

A move records the source face index, the corner index of the endpoint to remove, and a sign choosing its old boundary edge. The verifier checks that the reverse slide restores the original map with precisely the original face cycles up to cyclic rotation. Input maps occurring among the slide results are included in the neighbor counts.
