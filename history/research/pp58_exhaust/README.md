# Exhaustive core search at 58 vertices

The [report](../../output/pp58-exhaust/report.pdf) gives the curvature reduction, the catalogue dependencies and the length obstruction for the last marked sphere. The [local face tables](rows/README.md), [paired trapezoids](NORMALIZED.md) and [shared pentagon edge](shared/README.md) have separate replay instructions.

## Two separate pentagon contacts

From the project root, the following commands rebuild every host and test all contact placements. Use an empty working directory and the plantri 5.5 stream used at 59 and 60 vertices. The generator command is `plantri -Eh -c2 -m3 12 hosts.ec`. Its SHA-256 is `74bdfce9040eb52d844b0e821b619e0ef8635ace357f71535dba3711d03a61a5`.

```sh
work=$(mktemp -d)
tiles=output/pp58-exhaust/rows/separated/pentagons.gz
c++ -O3 -std=c++17 research/pp59_exhaust/hosts.cpp -o "$work/list"
c++ -O3 -std=c++17 research/pp59_exhaust/port_reduce.cpp -o "$work/reduce"
c++ -O3 -std=c++17 research/pp58_exhaust/separated_search.cpp -o "$work/search"
"$work/list" hosts.ec "$work/hosts"
python3 research/pp58_exhaust/separated_sites.py "$tiles" "$work"
"$work/reduce" "$work/input" "$work/reduced"
python3 research/pp58_exhaust/separated_jobs.py "$work/search" "$work/hosts" "$work" --workers 16
python3 research/pp58_exhaust/separated_receipt.py "$work" "$work/hosts" "$tiles" "$work/audit"
```

The stages screen all hosts, enumerate orbits of unordered contact-edge pairs, and partition longer jobs by their first unpaired trapezoid dart. Any capped job that reaches a terminal assignment is repeated with output enabled. The uncapped stage emits reconstructed, marked physical maps passing the necessary length tests. The receipt checks every stage against the expected work list and counts each emitted record. The [reference ledger](../../output/pp58-exhaust/separated/receipt.json) includes a positive control for map reconstruction and a second enumeration of the largest individual task. The [exact shared-edge length certificate](../../output/pp58-exhaust/norm_shared_maps.jsonl.gz) stores the marked map, length data and modular rank.
