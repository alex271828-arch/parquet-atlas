# Enumerating a five-face stratum

`enumerate_pp.py V p` enumerates candidate Pryakhin types with exactly `V` vertices and `p` pentagons. The five allowed facets are equiangular triangles, rectangles, 60°/120° parallelograms, 60°/120° trapezoids, and equiangular pentagons. Lengths are variables. Reflections give the same marked type. The supported range is `4 <= V <= 60`. The curvature bound handles any `p > 12` immediately.

## Running

From the project root, use Python 3.10 or later, a C++17 compiler (GCC or Clang), and SQLite development headers. The first search compiles the required worker. The two integers are the only mandatory arguments.

```sh
python3 research/pp_stratum/enumerate_pp.py 40 6 --plan
python3 research/pp_stratum/enumerate_pp.py 40 6 --workers 8 --work-dir "$HOME/pp-V40-p6"
python3 research/pp_stratum/enumerate_pp.py 40 6 --work-dir "$HOME/pp-V40-p6" --status
```

The installed command on `parquet-compute-01` is `/opt/pp-stratum/bin/pp-enumerate`, with the same arguments. The default work directory is `pp-V<V>-p<p>` under the current directory. Repeating a command resumes its work directory. A new parallel run creates twice as many shards as workers by default. Use `--shards` on the first invocation to choose a different partition. The worker count may change on resume. A one-worker run defaults to a single shard.

For a bounded trial, use `--chunk 100 --max-chunks 1`. The chunk size counts queued states expanded after initialization of the shard partition. Exit 0 from a search means candidate enumeration is complete, exit 2 means searchable work remains, and exit 1 indicates an error. `--plan` and `--status` only report information.

## Search and coverage

1. Derive the possible distributions of vertex stars, shared pentagon edges, and counts of triangles, rectangles, and oblique quadrilaterals from the two input integers. The list contains necessary inventories. An empty list certifies an empty stratum. The construction and the zero-excess rectangle cycle argument are in [inventory.tex](inventory.tex).
2. Let `n_k` count vertices incident to precisely `k` pentagons. When `p > 0` and every surviving inventory has `n_2 + 2 n_3 <= 2`, place all pentagons at the start, in every possible contact configuration. Fill the complement across a chosen boundary edge with a triangle or unresolved quadrilateral. This includes isolated point contacts, disconnected pentagons, and a face meeting several boundary arcs. For larger overlap, grow from one pentagon and allow the other pentagons to appear anywhere compatible with the target. For `p = 0`, start from each possible nonpentagonal root shape. The connected route is also available as an independent check with `--strategy connected`.
3. During growth filter by whole-face marking domains, compatible vertex stars, target curvature, face inventories and shared hinges. When the last pentagon is present its exact contact profile restricts the remaining face counts. At closure verify a 3-connected spherical map, resolve quadrilateral types and acute/obtuse markings, and deduplicate by the canonical marked map. The growth argument and checkpoint partition are in [engine.tex](engine.tex).
4. Collect distinct marked maps across all shards and export every candidate for later certification.

## Results

`candidates.jsonl` contains one record per distinct candidate, with a stable ID, face boundaries and marked angles. `candidate-result.json` records the count and SHA-256 digest after all shards finish. `--status` reports nodes, queue size, shard progress and the number of candidates collected in the ledger so far. Existing topology checkpoints can be resumed. Prior geometric decisions and certificate files remain available in their original locations.
