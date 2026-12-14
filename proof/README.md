# Verify the deposited classification records

Use Python 3.10 or later. The checker needs only the standard library. It reads files relative to its own location, makes no network requests and writes no files. You may move the enclosing directory and run the checker from a different working directory.

Keep these directories together after extracting the package.

```text
proof/
    check.py
    input/
results/
    inventory.tsv
    tables/
    ...
evidence/
    inventory.tsv
    ...
```

From the directory containing the three folders run

```sh
python3 -I -B proof/check.py --evidence
```

On Windows the equivalent command is `py -3 -I -B proof/check.py --evidence`. Use the name of your Python interpreter if it differs. The optional flags isolate Python from user packages and suppress bytecode caches. For a results-only check omit `--evidence`. There is no need to compile the earlier search engines or to extract the historical ZIP files.

## What the check establishes

* File sizes and SHA-256 digests match each requested inventory. The 19 mixed face words agree up to symmetry with the mixed words in the pass order. The constant seeds and the polygon angle sums are checked separately.
* The tables agree on the 28 passes, 13 families, 232 subdivisions, 7,322 ordinary core identifiers and 66,948 later map identifiers.
* B base and core identifiers, parent coverage, both branch totals and the ordinary-core counts reconcile. With evidence enabled, the recorded group fixed counts give the recorded orbit counts.
* The five-word records agree with the ancestry and finite selections. The larger-face streams agree with the supplied map index for the decagon, octagon and hexagon. With evidence enabled, the checker verifies the size of the recorded five-word menu, the validity of its priority list, the supplied zero open-root count and the empty undecided list.

A successful check is a consistency result for this snapshot. It does not derive the searches from the axioms, establish that every rejection is justified, independently recognize every standard solid or certify all geometric realizations. Those tasks remain part of the proposed clean enumeration. In particular, the absence of open roots in a stored summary is a recorded outcome.

See [formats.md](formats.md), the [results guide](../results/README.md) and the [evidence guide](../evidence/README.md) for conventions and scope.
