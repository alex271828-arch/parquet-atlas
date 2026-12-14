# Exhaustive 60-vertex PP search

The driver builds the face compatibility tables, reconstructs the 12-site core decorations, and writes compressed angular maps that survive the preliminary length tests. The two sectors are a forward regular-face control and the residual branch through a marked Z. The archived rooted-pentagon and rooted-Z classifications and the regular-faced classifications are inputs to the completeness argument. See the report and the final ledgers in `output/pp60-exhaust`.

## Repeat the combinatorial search

From the project root, supply plantri 5.5 and an unused working directory. The program checks the host stream against the exact production hash. It calls a C++17 compiler and gzip. Its table construction uses standard Python 3.10 or later.

```sh
python3 research/pp60_exhaust/run_search.py \
  --archives output --plantri /path/to/plantri \
  --work /path/to/new/pp60-run --workers 16 --parts 12
```

Use `--sector regular` for the short control. Its seven oriented orbit representatives cover 71 assignments and yield six maps up to reflection. The 23 host IDs, the production commands and the wall time are in `results/broad_run_completion.json`. The production runs used different shard sizes per host. The executable snapshots and tables are in `results/executed-engines.tar.gz`. Every completed stream has a row count and digest in `results/host_coverage.json`.

## Replay the geometric exclusions

Run the following from the project root. The broad certificate uses the project's scientific Python environment with python-flint 0.9, NumPy, SciPy and SymPy. The deep certificate uses standard Python only. Both read the committed terminal reconciliation. Each invocation computes the exact length obstructions again and runs the independent convex-hull interval checker. The broad replay also reconstructs and certifies the exceptional 116-triangle hull. A separate three-face fold obstruction for the same exceptional map is saved with the results.

```sh
proofs=output/pp60-exhaust
verifier=$(mktemp -d)
tar xzf "$proofs/bi-v4-verifier.tar.gz" -C "$verifier"
python3 research/pp60_exhaust/certify_finished.py \
  "$proofs/metric-final/broad" "$proofs/bend-certificates" "$verifier" \
  /tmp/pp60-verified-broad.json --simplicial "$proofs/exception-simplicial.json.gz"
python3 -S research/pp60_exhaust/certify_finished.py \
  "$proofs/metric-final/deep" "$proofs/bend-certificates" "$verifier" \
  /tmp/pp60-verified-deep.json
```

The machine-readable records `verified-broad.json` and `verified-deep.json` are the results of these replays on parquet-compute-01. The two compressed `types.tsv.gz` files map the canonical marked types to their intrinsic metric or their individual exception record. Face indices and signed height intervals in the bend certificates refer to the stored metric representative. A headerless plantri host number denotes the zero-based record index of the recorded stream.
