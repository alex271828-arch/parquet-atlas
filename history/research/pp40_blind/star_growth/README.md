# Search by completing adjacent vertex stars

This version enumerates closed marked maps with a prescribed vertex count from 4 through 60. It selects an edge incident to one boundary vertex and keeps selecting edges there until its entire star is known. The next preferred vertex has the largest number of already completed neighbors. Ties favor the most assembled star and then the earliest vertex label. If the vertex touches several unfilled regions, the smallest such boundary is used. With `--hinges`, each insertion checks compatibility of the known dihedral intervals at adjacent completed stars. Combinatorial candidates still require an exact realization decision.

Build from the repository root. The source includes the generic face grammar and existing validated angular lookup tables.

```sh
c++ -O3 -std=c++17 research/pp40_blind/star_growth/star_growth.cpp -lsqlite3 -o star-growth
./star-growth 40 all star-40.sqlite 5000 --hinges
```

Rerunning the identical command advances the same checkpoint by at most another 5,000 expansions. The output reports cumulative expanded nodes, pending fragments, distinct marked spheres, admissible insertions that split an unfilled region, and aggregate closed-star events across children. The `wall_search_seconds` field measures this invocation's expansion loop. The engine stores both cyclic boundaries and the currently selected star. Search and checkpoint updates are in SQLite transactions. It stores the DFS frontier and unique closed maps. A closed map has the same canonical, reflection-invariant key and packed marked-face format as the current disk engine.

Use `--policy=first` for an alternative with the same representation, admissibility tests and input roots. It picks the middle edge in the first unfilled region each time. Use `--start-body-hex=...` to start from a packed ordinary disk (from an incumbent checkpoint) and enumerate its unrestricted supermaps. The incumbent canonical-deletion subtree and the unrestricted supermap tree represent different sets of growth histories. Root-to-exhaustion comparisons give matching closed map sets.

## Coverage

Begin with one marked face. Any target sphere has at least one of the root kinds chosen by the inherited curvature analysis. Fix an embedding of that face and its oriented root dart in the target. At every stage the known faces form an edge-connected subset. The interiors of the complementary regions are open disks, each stored by its cyclic boundary, oriented towards the yet unfilled side. Different boundary cycles can meet at vertices.

The selected frontier edge belongs to a unique next face in the target. The interior of that face lies in the particular complementary region on the selected side. Its already encountered vertices lie on that region's boundary in cyclic order. Each other vertex is new. The generator enumerates all such ordered contacts starting with the selected edge and all cyclically compatible angular markings. Between successive old contacts, the new face either uses an existing rim edge or draws a chord or a path through fresh vertices. In the latter cases that path and the intervening old boundary arc bound one new complementary disk. The boundaries remain simple because the old boundary and the new polygon separately have distinct vertices. A matched edge makes no new region. A complete match closes the region. This proves by induction that the target remains covered, including insertions that meet the rim in several disjoint arcs or at other isolated vertices. The intermediate union may fail to be a disk. The ambient surface remains a sphere.

The inherited checks for proper face intersection and full vertex-star quotas apply to this representation. At a point incident to several holes, each remaining sector needs at least one additional corner. The cyclic rim test therefore treats two neighboring unfilled sides in one sector as either one corner with enough corners left for the other sectors, or as two distinct corners with the same reservation. With one remaining sector the original disk rule applies. The shared-hinge filter uses only completely assembled stars. Thus these necessary conditions preserve all convex completions. There is no incumbent canonical deletion check in this tree; the chosen dart and the next face of a fixed oriented, face-rooted target already determine the path. Different initial placements of the rooted face may yield the same closed sphere and are merged by the closed-map key.

## Disk-only virtual-star lookahead

`disk_probe.cpp` uses the incumbent canonical disk extension at every step. An auxiliary angular test picks the rim vertex with the most completed neighbors, then the largest assembled sector. It tries every eligible complete cyclic angle word extending that sector. For each word it tests certified dihedral intervals and cell transitions at the selected star, its enclosed neighbors and the already enclosed endpoints of their spokes. If every word fails, no convex continuation of the disk is possible. The test introduces no physical vertex or face. It permits all identifications in whatever future faces realize the missing angles. An untested or inconclusive disk stays in the search.

```sh
c++ -O3 -std=c++17 research/pp40_blind/star_growth/disk_probe.cpp -lsqlite3 -o disk-probe
./disk-probe 40 all disk-probe-40.sqlite 5000 --hinges
```

The independent `probe_tested` and `probe_rejected` counters measure the virtual-star test after the existing filters. `--hinges` enables the incumbent's closed-star filter as well. The physical frontier and every addition in this version are simple disks up to the final closure. The `disk_probe_bench.cpp` harness times identical canonical extension code with and without this one extra test.

## Parallel direct-star search

The optional `star_shards.cpp` driver accepts the same arguments as the direct engine and an additional `--shard=i/n` option, with indices starting at zero. At a fresh checkpoint it expands the roots exactly two steps, then assigns open states round-robin in deterministic order. The focus and every complementary boundary are preserved in each assigned state. At (V=40) this gives 138 three-face starting states. Each worker checkpoints its own DFS frontier; rerunning its original command resumes it. A zero node budget initializes a checkpoint without expanding any of the assigned states.

All shards use the same vertex count, face population, pruning and picker options, and number of shards. The configuration binds each checkpoint to its shard index. Every shard regenerates the small shared prefix on initialization. Shard zero counts its expansions and retains all completions occurring in that prefix. Consequently the summed expansion count equals the ordinary run's count, independent of resumes. A mathematical type reached through more than one rooted placement may appear on several shards.

From the project root, these commands build and initialize 32 independent checkpoints:

```sh
src=research/pp40_blind/star_growth
c++ -O3 -std=c++17 "$src/star_shards.cpp" -lsqlite3 -o ./star-sharded
mkdir -p ./v40-shards
seq 0 31 | xargs -P 32 -I '{}' ./star-sharded 40 all ./v40-shards/part-{}.sqlite 0 --hinges --shard={}/32
```

To advance shard 7 by up to 10,000 expansions, run `./star-sharded 40 all ./v40-shards/part-7.sqlite 10000 --hinges --shard=7/32`. To combine an exhausted family, run `python3 "$src/shard_merge.py" v40-merged.sqlite ./v40-shards/part-*.sqlite`. The merger validates the complete set of shard identities, the common initial-frontier fingerprint, the coverage of all assigned roots and exhaustion of every frontier. It publishes a new database with one row per canonical closed marked-map key. Exact realization decisions follow the usual certification step. Shard counts balance the numbers of initial states; their continuation trees can differ substantially in size.
