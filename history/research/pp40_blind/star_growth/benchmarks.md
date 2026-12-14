# Blind V=40 comparison on parquet-compute-01

The root trials start from the five angular face words and the target vertex count. The seven fixed-population trials draw one uniformly from the all-five-positive tuples at each pentagon count 6 through 12, subject to Euler's equation, using seed 401121. The harness reads no PP list.

The same single-process in-memory DFS harness measures both generators. It counts expanded states, surviving children, closed marked map keys, and process CPU time after rule construction. The disk generator uses canonical deletion and sibling-key deduplication. The new generator fixes the next frontier edge; `neighbor` keeps completing a vertex next to a completed star, and `first` selects an ordinary boundary edge without that preference. `-hinges` enables the existing angular filter in either generator. A node is an expanded partial map; the trees can have different numbers of such nodes for the same mathematical problem.

From the project root:

```sh
src=research/pp40_blind/star_growth
work=output/pp40-blind/star-growth/bench
c++ -O3 -std=c++17 -DPP_SHARED_HINGES "$src/bench_driver.cpp" -lsqlite3 -o /tmp/pp-stock-bench
c++ -O3 -std=c++17 -DBENCH_STAR "$src/bench_driver.cpp" -lsqlite3 -o /tmp/pp-star-bench
python3 "$src/bench_profiles.py" > "$work/profiles.txt"
printf '40 all\n' | /tmp/pp-stock-bench 100000000 14 stock-hinges
printf '40 all\n' | /tmp/pp-star-bench 100000000 14 first-hinges
printf '40 all\n' | /tmp/pp-star-bench 100000000 14 neighbor-hinges
/tmp/pp-stock-bench 1500 5 stock-hinges < "$work/profiles.txt"
/tmp/pp-star-bench 1500 5 neighbor-hinges < "$work/profiles.txt"
/tmp/pp-star-bench 10000 1.2 neighbor-hinges < "$work/frozen.txt"
python3 "$src/bench_report.py" "$work"
```

The unrestricted stock tests used a 3000 expansion cap and the 14 CPU-second limit; both reached the time limit. The unrestricted new-mode rows prefixed `fixedcpu-` used 14 CPU seconds with the larger node ceiling shown above. Shorter 3,000-node new-mode trials and seven population trials are retained separately. The wall scheduler ran other jobs on the machine; timings are process CPU, excluding other processes. The harness checks its CPU ceiling every eight expansions. Initialization time is in each raw result.

The frozen panel contains 35 uniformly sampled waiting disks from the older blind 5,000-expansion frontier of 349 disks. Its independent sampling record is `output/pp40-blind/hinge-growth/v40-sample.json` (seed 704391). Both new policies fully enumerate the same extensions of a marked seed disk. The stock canonical-parent rule keeps only continuations consistent with its existing shelling order, which can skip completions of an arbitrary supplied seed that it would have generated through a different prefix. For this reason, comparisons of subtree exhaustion from those arbitrary disks have identical mathematical targets for the two new policies. Comparisons with the old generator use all-mode and fixed-population roots.

Angular observations record the first and every eighth expanded map in each face-count bin. A star is complete when every incident edge has both incident faces in the patch. An adjacent pair is an edge joining two such vertices. These are DFS-prefix diagnostics; trees and orders differ. The matched sampler never deduces full-search times from queue length, wall-clock throughput or a censored subtree.

The optional last numeric argument exhausts the tree through the stated number of faces and instruments every visited state. For example, `printf '40 all\n' | /tmp/pp-star-bench 30000000 90 neighbor-hinges 4` enumerates the four-face prefix. The `depth4-` results compare the entire rooted prefixes on -01, including terminal states; the combinatorial enumeration is bounded by face count. Prefix widths are numbers of construction states and are not numbers of inequivalent polyhedra. `two-replay-first-hinges.jsonl` extends the neutral time budget to 30 seconds for the two disks completed by the neighbor policy in the shorter trial. These two particular probes were selected using that preceding result.
