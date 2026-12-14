# Interval check for the unpaired normalized V40 metrics

The baseline is the project's `crp_bi_certifier_v4` package, also installed on `-01` in `/var/tmp/pp57-blind/bi`. Apply `squared-chords.patch` using `patch -p1` in a separate copy. Rebuild the package's numerical helper with its normal build command. The exact checker uses only the Python standard library.

Supply JSON lines containing `cid`, the list of cyclic faces `faces`, and `squared_chords`. The latter is a dictionary of exact squared distances for every pair of vertices of each of the three nonregular quadrilaterals. A key has the form `u-v` with `u<v`. Other cells have unit sides and are regular. Each custom cell must be a 2-by-1 rectangle, a 2-by-1 parallelogram with angles 60 and 120 degrees, or a trapezoid with edge lengths 2,1,1,1 and diagonals of length sqrt(3). Consistency and the exact vertex angle sums are verified before the uniqueness theorem for the convex metric is applied.

```sh
python decide.py /var/tmp/pp40-blind/custom-bi /var/tmp/pp40-blind/short-54/metrics.jsonl /var/tmp/pp40-blind/custom-run --workers 7
```

The driver accepts an exclusion only if the independently replayed convexity certificate has a strictly nonzero signed height on an original pentagon. A root without a convex identification remains unresolved. Each receipt binds the compressed certificate and input chords by SHA-256. To replay one compressed certificate locally, decompress to a fresh JSON file and pass its path to `python -S check.py` in the patched package. The positive control was the unit-edge pentagonal prism with its five lateral faces elongated to height two.

The local results are in `output/pp40-blind/short-lattice/bi`: the batch receipt, witness index, all 52 per-input records and compressed certificates. Four first-pass numerical enclosures needed a separate convexity argument; all 52 inputs independently have local adjacent-crease exclusions.
