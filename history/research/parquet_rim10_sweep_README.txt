Count-first sweep for the decagonal parquet-polyhedron classification

This package searches the 60,491 first layers on all 1,258 canonical rims of the
n=10 belt around B=(3,6,6,6,6). A search type records facet incidences and
corner labels up to symmetry. The baseline is the 22,848,864 previously
constructed unmarked decagonal types.

Running the sweep

Extract the same ZIP on each Mac. From the extracted directory, set up Python
3.10 and the bundled dependency versions on each machine. Linux uses the same
commands.

    python3.10 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt

To use one machine, start or resume the full sweep with

    .venv/bin/python research/parquet_rim10_sweep.py --output full-sweep

To divide the sweep between two Macs, use separate local working directories.
Run this on the first Mac

    .venv/bin/python research/parquet_rim10_sweep.py --output sweep-mac1 --shard 1/2

Run this on the second Mac

    .venv/bin/python research/parquet_rim10_sweep.py --output sweep-mac2 --shard 2/2

For Macs with roughly a 2:1 throughput ratio, choose three shards instead.
Start the faster Mac with --shard 1/3 --shard 2/3 and the other with
--shard 3/3. Shards are assigned by descending estimated rim work in
round-robin order. Complete first layers remain reusable with a changed shard
selection on the same machine.

The default uses the available CPU workers. Add --jobs N to choose the number
of concurrent workers. A completed layer is committed to its local checkpoint.
After a stop or power loss, rerun that machine's command with its original
output directory. An interrupted layer may be searched again. Both machines
must use the same archive throughout the sweep.

While the sweep runs, open another terminal in the extracted directory on
either Mac to view a snapshot of that machine's saved assignment. For Mac 1:

    .venv/bin/python research/parquet_rim10_sweep.py --output sweep-mac1 --status

When both runs have stopped, copy their output directories to one machine.
Merge and check progress there:

    .venv/bin/python research/parquet_rim10_sweep.py --output combined --merge sweep-mac1 sweep-mac2
    .venv/bin/python research/parquet_rim10_sweep.py --output combined --status

To try the program on a small case first, this uses a separate directory:

    .venv/bin/python research/parquet_rim10_sweep.py --output pilot --rim 17 17 17 --max-layers 2 --jobs 1
    .venv/bin/python research/parquet_rim10_sweep.py --output pilot --rim 17 17 17 --jobs 1

Why the count certifies a layer

Fix the seed orientation and the entire strip-and-bridge assignment. Each
distinct oriented type in the known families for this assignment must reach
a terminal leaf in the angular search. Each leaf describes at most one such
oriented map. This gives a lower bound for the number of terminal leaves. If
the tree has been exhausted and equality holds, every realizable closure of
this layer already belongs to the known families. Several leaves can represent
one map, so an excess calls for detailed comparison of canonical maps. An
open angular branch or a deficit also runs the detailed check. A complete
leaf count below the known lower bound is recorded as an audit error and
keeps the layer open. The oriented lower bound accounts for reflection-fixed
decorations where applicable.

The detailed search compares maps up to symmetry and attempts an exact metric
certificate for a candidate outside the known families. Records of unresolved
branches or uncertified candidates keep the corresponding layer open. A whole
n=10 count requires certificates for every layer and a union of the certified
discoveries up to unmarked equivalence. Summing the per-layer type counts
would count some polyhedra several times.

Reading the result

The checkpoint is sweep.sqlite under --output. A rim counts as processed when
every layer has received a final audit. It counts as certified when every
layer is exhausted. Progress lines give the percentage of assigned rims
processed, how many are certified, and processed and total layer counts.
Use --progress-seconds 30 to set the display interval. --max-layers N limits
the number of new layer attempts in an invocation. Both the unrestricted run
and shard runs use output/rim10-count-sweep by default. The examples above
use named directories so that the two machine checkpoints are easy to merge.

To inspect the certificates for one rim:

    .venv/bin/python research/parquet_rim10_sweep.py --output combined --export-rim 17 17 17

This writes certificates-17-17-17.json in the combined output directory.
In report.json, new_pp_types contains certified discoveries up to unmarked
symmetry. exact_global_unmarked_types is null until global_exhausted is true.
A complete census reports the baseline plus the globally distinct discoveries.
For a working shard, selection_complete refers to that shard.
Exit status 0 from a sweep certifies its selected run, 2 covers unfinished
searches and input errors, and 130 indicates interruption. The --status
command returns 0 for a readable checkpoint; use the completeness field in
the report to assess the mathematics.

To run the packaged regressions, including the oriented-count comparisons
against the 23 saved control layers, use:

    .venv/bin/python -m unittest discover -s research -p 'test_parquet_rim10*.py'
