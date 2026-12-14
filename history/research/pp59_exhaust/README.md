# Exhaustive 59-vertex core search

The 59-vertex stratum of PP(A,Z,3³,4⁴,5⁵) is empty. The search splits its unique double-pentagon corner into a marked edge before contracting the twelve pentagons. The [mathematical report](../../output/pp59-exhaust/report.pdf) describes the reduction and the two trapezoid cases.

## Replay the unpaired-long-base case

From the project root, supply the headerless plantri 5.5 stream from the 60-vertex run. To regenerate the stream, use `plantri -Eh -c2 -m3 12 hosts.ec`. The driver verifies its digest. Python 3.10+, a C++17 compiler and a fresh work directory suffice for the host replay.

```sh
python3 research/pp59_exhaust/replay_hosts.py \
  --hosts /path/to/hosts.ec --work /path/to/pp59-replay --workers 26
```

The driver rebuilds 5,451 distinct hosts, tests every host, expands the remaining assignments into physical 59-vertex maps and checks necessary strict edge-length constraints. It writes per-host records, compressed survivor streams and a completion receipt. Each of the 60 final icosahedral shards specifies the first unpaired long-base dart, with the exceptional edge fixed using the verified edge-transitive host symmetry. The [verified receipt](../../output/pp59-exhaust/host-search/receipt.json) records the run on `parquet-compute-01`.

The [face-table guide](ROW_TABLE.md) gives the separate replay of the archived local restrictions. The reference host driver reads that table and the saved exceptional pentagon rim masks. The experimental disk-pair exclusions are absent from the reference run.

## Replay the paired-long-base case

With an unmodified Buckygen 1.1 executable and a C++17 compiler, run from the project root. The independent checker reads headerless planar code. The stderr stream contains Buckygen's generation counts.

```sh
c++ -O3 -std=c++17 research/pp59_exhaust/pent_fullerene_replay.cpp -o /tmp/pp59-fullerene-check
buckygen -IhS71 80 | /tmp/pp59-fullerene-check
```

The five columns give the order, number generated, number with a unique double corner, number also passing the hexagon-center test and the 60-vertex positive control. The [paired-branch receipt](../../output/pp59-exhaust/paired-fullerene.json) lists all ten orders. The [catalogue audit](../../output/pp59-exhaust/catalogue-audit.json) accounts separately for the closed and pending archive entries.
