# Running Filter on all nine passes

The `filter-all` wrapper checks a completed [Census](../census-2.0/README.md),
then runs [Filter](../filter-2.1/README.md) through F, FE and FDE in each pass.
It writes a journal per pass and a final report. UniSwift and Coordinates
run separately.

## Local calculation

Use Linux or macOS, Python 3.10 through 3.12, system `sort` and a C++17
compiler supporting signed 128-bit integers. Set `CXX` to select a compiler.
With your Python environment activated, start in the repository root.
The first two commands install the dependencies for these stages and show the
plan. The last two start the full calculation, which can take substantial time
and disk space. Choose empty destinations. The [single-pass instructions](../filter-2.1/README.md)
cover smaller runs.

```sh
python3 -m pip install -r software/census-2.0/requirements.txt -r software/filter-2.1/requirements.txt
./software/census-2.0/census all --plan
./software/census-2.0/census all --output work/census --workers 8 --deep
./software/sequence-1.1/filter-all --input work/census --output work/filter --workers 8
```

The wrapper uses the Filter interpreter. Set `SRP_FILTER_PYTHON` to override it.
By default all available local CPUs participate. A positive `--workers` value
limits local parallelism. The wrapper reads the Census receipts and verifies
their digests before dispatch. It uses the order 11, 9, 7, 10, 8, 6, 5, 4, 3.
The fixed orders of F tests for passes 10, 6 and 5 are in
[all_passes.py](../filter-2.1/all_passes.py).

## Status, recovery and verification

Run each command as needed. Resume requires the same source and Census
but permits different worker counts.

```sh
./software/sequence-1.1/filter-all --output work/filter --status
./software/sequence-1.1/filter-all --input work/census --output work/filter --resume --workers 4
./software/sequence-1.1/filter-all --input work/census --output work/filter --verify
```

Keep the pass directories, SQLite journals, `selection.json` and session records
together. The local coordinator commits results by parent position, writes survivors
in input order and verifies the accounting after each pass. The final
`complete.json` gives totals and report hashes. Pass 5, for example, supplies
`work/filter/pass-05/5FDE.jsonl` to the next stage. Match entries across runs
by `candidate_id`. To replay geometric exclusions from these journals use the
[single-pass command](../filter-2.1/README.md) with `--replay all` or a candidate ID.

## Optional SSH workers

The default run is entirely local. To enlist trusted machines, add
`--extra workers.json` on launch or resume. Here is a sample file using an SSH
alias configured by the operator.

```json
{
  "node1": {"host": "worker1", "python": "python3.11", "workers": 12}
}
```

SSH uses noninteractive authentication and strict host-key checks. Each
worker machine needs the compiler and Python prerequisites above. The wrapper
sends Filter source and map batches, checks source hashes and creates a
dedicated environment under `~/.local/share/srp-filter-2.1` on the remote host.
Setup needs `venv`, `pip` and access to the pinned wheels. Alternatively set
`existing` to the path of a prepared remote Python interpreter in the worker
entry. Worker settings and interpreter paths are recorded in the local session
journal. Keep those site-specific files private.

Use `--hosts local,node1` to select a subset of configured workers. The local
coordinator is required. If a remote disconnects, outstanding batches return
to the queue. Use `--require-all` to stop on any disconnection. An invalid
answer or a worker exception stops the run. Missing answers never count as
exclusions.
