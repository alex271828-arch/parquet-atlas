# Supporting records from the original runs

The [inventory](inventory.tsv) covers 81 files. Each entry lists the relative path under this directory, its original location, byte length and SHA-256 digest. The files retain their original names or the corresponding locations in the planned distribution. Intermediate search states and final outcomes are distinct.

- [17-B](17-B/) includes angular candidates, seven-word search coverage, decagonal and link records, and the fixed counts for the ordinary and paired branches.
- [five](five/) includes the eight search groups, coverage and screening, metric recognition, equality and rectangle checks, and the development summary. The recognition file named `unresolved.json.gz` records an intermediate group. See `recognition/unit-check.json` for its follow-up and `development.json` for the final status.

With this directory next to `results/`, run `python3 proof/check.py --evidence` from the repository root. In addition to the result checks, this verifies the evidence inventory, the recorded zero open roots and empty undecided list for the five-word search, and the arithmetic of the supplied fixed counts for B. Original worker fingerprints and logs document those runs. They do not verify the code of a future implementation.

This is a partial evidence collection. The checker does not reproduce the searches, derive the fixed counts or verify every rejection certificate.
