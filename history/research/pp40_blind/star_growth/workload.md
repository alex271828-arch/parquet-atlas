# Blind workload measurement at 40 vertices

These tests use the five angular face words and a target of forty vertices. They count open nodes which the specified unsharded DFS would expand on the way to exhaustion, including nodes with no continuation. They do not estimate the number of realized polyhedra.

`walk_size.cpp` starts at a production root and picks an open child uniformly at each expansion. In the disk reference the canonical inverse is enabled and sibling keys are deduplicated. The star engine has a deterministic choice of the next edge and expands each emitted open child. The simple-hole probe follows only children with one remaining hole. Its tree is a subset of the actual neighbor engine's tree. The two-ply sampler pools all open grandchildren before drawing. Its depth is counted in *pairs* of face additions.

`beam_size.cpp` samples multiple continuations together, using uniform reservoir sampling without replacement from a layer of emitted children. If it kept m parents, and they emit B children in total, multiply the estimated layer width by B/m. Start at the true count of roots. For any node, its expected weighted contribution equals one: conditionally on retention of its parent, each child has the same inclusion probability and the weight is increased by its reciprocal. Thus the expected estimate X at a given depth equals the width N of that tree at that depth. This also applies to the width-one random walk. Extinction contributes zero to all deeper layers.

To avoid treating a volatile sample mean as a completion forecast, the reporting script counts occurrences of X at or above preset powers of two. For any threshold t, N is at least t times the probability of this event. Inverting a one-sided binomial tail on independent runs gives a lower bound for that probability. We allow 65 thresholds, every inspected depth of each design and up to eight reported ensembles, using a total error budget of 0.05. The resulting simultaneous bounds can be summed across disjoint depths of a single tree. Across probes of the same tree take the largest lower bound. The scripts use rational arithmetic to reconstruct sample weights; the integer verifier additionally checks the final binomial inequalities. The confidence interpretation models the pseudorandom draws as independent uniform choices. Runtime conversions assume a specified throughput and core count.

Build from the workspace root using C++17 and SQLite. The primary V40 sampling design and raw fanouts are retained in [the workload directory](../../../output/pp40-star-growth). The separate fixed-input throughput and correctness experiments are recorded in [the benchmark directory](../../../output/pp40-blind/star-growth).

```sh
s=research/pp40_blind/star_growth
c++ -std=c++17 -O3 -DPP_SHARED_HINGES "$s/walk_size.cpp" -lsqlite3 -o /tmp/pp-walk-disk
c++ -std=c++17 -O3 -DWALK_STAR "$s/walk_size.cpp" -lsqlite3 -o /tmp/pp-walk-star
c++ -std=c++17 -O3 -DWALK_STAR -DWALK_SIMPLE "$s/walk_size.cpp" -lsqlite3 -o /tmp/pp-walk-simple
c++ -std=c++17 -O3 -DWALK_STAR -DWALK_SIMPLE -DWALK_TWO_PLY "$s/walk_size.cpp" -lsqlite3 -o /tmp/pp-walk-pairs
c++ -std=c++17 -O3 -DWALK_STAR "$s/beam_size.cpp" -lsqlite3 -o /tmp/pp-beam-star
c++ -std=c++17 -O3 -DWALK_STAR -DWALK_SIMPLE -DWALK_TWO_PLY "$s/beam_size.cpp" -lsqlite3 -o /tmp/pp-beam-pairs

/tmp/pp-walk-disk 40 2026121109 0 192 32 0 > disk.walks
/tmp/pp-walk-star 40 2026121109 0 192 32 1 > star.walks
/tmp/pp-walk-simple 40 2026121117 0 2048 48 1 > simple.walks
/tmp/pp-walk-pairs 40 2026121131 0 256 16 1 > pairs.walks
/tmp/pp-beam-star 40 2026121149 0 96 44 16 1 > star.beams
/tmp/pp-beam-pairs 40 2026121161 0 64 20 16 1 > pairs.beams

python3 "$s/walk_report.py" --paths 64 --depth 20 --beam-width 16 --groups 8 --out beam-pairs.json pairs.beams
python3 "$s/verify_walk_report.py" beam-pairs.json
```
