# Five-word angular bases without positive lengths

The [unified seven-word enumeration](../README.md) gives the current upper bound. The historical account below predates it.

The [AMS-LaTeX proof](five.tex) supplements the [angular reduction](../pass-b-bases.tex). A base counts only if an ordinary core of an actual pass B type reduces to it.

## Reproduce from the five words

Run in the [pass Z environment](../../z_universal/strict/growth/sources/README.md) from the project root with assertions enabled. The worker uses C++20, POSIX fork and 128-bit integers. Python 3.10 needs python-flint, NumPy, SciPy and the project dependencies.

```sh
python3.10 -B research/b_universal/five/all.py --workers 32
```

This rebuilds the menu from T, R, P, A and Z, writes the worker in `tmp/b-universal/five/fresh`, grows complete marked stars, checks the coverage log, unroots the completions, tests the uncorrected lengths, inverts the three reductions, then certifies and replays the decisions. No pass B or pass Z catalogue is required. The two small source programs for the initial word and fold tables are `build.py` and `pins.py`. The worker reuses the angular part of the [pass Z growth code](../../z_universal/strict/growth/sources/early.py). The edits in `build.py` remove the old test on uncorrected partial lengths and the two-trapezoid requirement. The new necessary test is in `flex.hpp`. The `marked.py` generator chooses the marked B precursor and imposes its necessary folds.

Use `--work OTHER_DIRECTORY --out OTHER_DIRECTORY_2` for an independent copy. Choose a fresh directory for reruns. An incomplete worker transcript fails assembly. Preparing tables and compiling can be done separately with `--mode prepare`. The numerical kernel solvers furnish proposals only. A flat witness is checked as a negative certificate by the weak-link lemma. An unknown final decision is an error.

## Verify the saved census

The proof output is [here](../../../output/b-universal/five). Check the full codes, uncorrected lengths, weak witnesses, inverse calculation, final certificates and reduction back to the bases with

```sh
D=research/b_universal/five
O=output/b-universal/five
python3.10 -B "$D/finish.py" "$O/raw.json.gz" "$O" --workers 6 --verify-only
```

This verification starts after growth. Repeating the initial command independently tests search coverage. The files `coverage.json`, `marks` and the worker transcripts retain root counts and the precise order of the starting words. Output order of parallel workers can vary. The canonical sets are independent of that order.

* `contributing-bases.json.gz` and `certified.json.gz` contain sorted full dart tuples. Each dart records its corner label, successor around the face and twin.
* `parents.json` gives the base index of each certified core. Both lists are zero-based.
* `weak.jsonl.gz` and `proofs.jsonl.gz` hold the weak exclusions and final core certificates.

The separate command `python3.10 -B research/b_universal/five/compare.py` is optional and uses the earlier B catalogue for a post hoc comparison. The file `fibres.json` records the size of each inverse family. The diagnostic experiment in `walls.py` uses the Z catalogue and plays no role in the proof.

## Independent check of the starting order

The separate `split.py` uses the same necessary conditions with two different choices of root. It starts at the least trapezoid for indices 0 through 895 and then marks a source of B with these collars removed. Its 244 remaining starts include the hard triangle. Its final lists agree exactly with the one-order run. This second experiment is unnecessary for reproduction of the proof.
