# Formats and conventions

All ordinary text inputs are UTF-8. Tables use a header and either tabs for TSV or commas for CSV. A .gz suffix means gzip. JSONL contains one JSON value per line. The archived decagon stream in the deposit begins with a header.

## Face words

In a cyclic word a label k stands for the interior angle (1 − 2/k)π. The sum of the reciprocals of the labels must be one. Rotation and reversal of a word are equivalent. Labels specify angles and do not fix lengths.

[words.tsv](input/words.tsv) records the constant rule and the 19 mixed words in the order transcribed from Pryakhin, Lemma 1. [order.tsv](input/order.tsv) uses the order in which the enumeration assigns a finished type to its earliest eligible face. Its first two characters give the ordinal of the pass. The four parametric constructions in [standards.json](input/standards.json) are excluded from the finite total.

[five-order.txt](input/five-order.txt) is the priority prefix of the five-word search. The complete schedule must also cover its complement in the derived collar list. The snapshot check verifies that priority indices are distinct and in range. The fresh search derives the full permutation and verifies which entries can own a map.

## Data and identity

A labelled dart array gives the corner label, next dart around its face and twin of each dart. Indices start at zero. For the original B, five-word and decagon arrays, the recorded identifier is SHA-256 of the ASCII representation of the tuple of integer triples in the stored order. This checks identity of the stored encodings. Testing isomorphism without a marking also requires minimization over starting darts and both orientations.

Base and core numbers refer to their own local tables. The B parent and count tables require the branch as well as the index. Aggregate family addresses and local indices are different identifiers. A core can have descendants in several passes.

The two inventory files record the byte length and SHA-256 of each payload as distributed, before decompression. Source names are provenance labels only. No original workspace path is opened by the checker.

## Fresh outputs

Paths in this section are relative to the directory passed to `--out`. All JSON indices are zero-based. Each run includes `receipt.json` with the task name and counts, and `evidence/stars.json` with the least representative of each cyclic star under rotations and reversal. Gzip streams have a fixed timestamp and an empty filename field. When comparing across different compression libraries, compare decompressed contents.

* `evidence/28-C3/candidates.json` gives sorted vertex triples for every candidate. A positive certificate has an integer `center` per vertex and a common positive `scale`. Divide by the scale to obtain the center in unit-edge coordinates. The verifier uses a radius of one hundred-thousandth in these units. A standard type additionally has a family and order. A negative certificate gives the sequence of removed vertices in `tips` and the final obstruction in `reason`.
* `results/28-C3/types.jsonl.gz` contains the finite unmarked type stream sorted by the entire dart array. Each line records `darts` and `id`. The digest is an index. Equality is decided by comparing the arrays.
* `evidence/five/menu.json.gz` contains the ordered `stars` and `collars` and the parallel array `cells`. The first symbol of a star is the central sector. Reading those first symbols recovers the face word. Within a collar, entry i of the cell list describes the edge entering vertex i. Bit j of the hexadecimal mask permits the closed cosine interval from −1 + j/64 to −1 + (j+1)/64. High digits come first. A point on a shared endpoint can use either cell. These masks are outer bounds on possibilities.

Collars are sorted first by decreasing sum of the charges (defect in degrees minus 12 per pentagon corner, divided by 30), then by increasing total star length and lexicographically. This order supplies reproducible indices. The priority file is first used after the menu has been generated.

## Five-word search and development

The task `five-bases` includes the menu above. Under `evidence/five/` it adds the following records.

* `search/coverage.json` gives the digest of the exact fold transport table and each group's ordered menu of global collar indices, table digest, charge bound, symmetry mode and half-open interval `[first, end)` of local owner indices.
* `search/GROUP/ledger.json` has one row per job in owner order. Fields are local index, nodes, marked outputs, completion flag, required charge mask, unfinished charge mask, sum of charge multiplicities and fold rejections. Timings and process assignments are omitted.
* `search/GROUP/closed.maps.gz` contains sorted marked maps with multiplicity. The first face is the chosen owner. Each corner gives a vertex number and a star index. The decoder checks that the star rotates correctly around the vertex.
* `search/raw.json.gz` is the sorted union of canonical maps before geometric screening. `recognition/certificates.jsonl.gz`, `recognition/screen.json` and `recognition/bases.json.gz` record the screening decisions, counts and prospective bases.

Under `results/five/`, `bases.json.gz`, `cores.json.gz` and `types.json.gz` are sorted arrays of canonical maps. The rows of `ancestry.tsv` point from each type to its core and base by zero-based array position and give the first eligible word. `development.json` reports the outcomes. `core-certificates.jsonl.gz` follows the sorted candidate cores that reach the full fan test. `unused.json.gz` records prospective bases without descendants. `undecided.json.gz` must be empty.

The receipt distinguishes the full development from the finite counts and records the traversal mode. A finite ancestor is one with at least one finite descendant. The six standard types share some ancestors with finite types.

The writer chooses the sign of each integer relation so its last coefficient is positive. Unit-metric witnesses put the first vertex at the origin, the next on the positive first axis and the third in the first coordinate plane. They round the numerical starting points to eleven decimal places and order disjoint flips consistently. The verifier recomputes the intrinsic changes and interval proof. Rounding never enters the exact metric. Compare map arrays and verify certificates when testing a different platform. Different valid numerical witnesses may exist.

## Pass B

The task `B` reads the ordered words from pass 17 onward. A directory produced with `--out DIR` has its own `receipt.json`, `evidence/17-B` and `results/17-B`. It can be checked without the deposited records.

* `search/menu.json.gz` contains the directed stars, ordered collars and fold masks. `search/coverage.json` records propagation counts, root counts, nodes, emitted maps, deduplicated maps and transport digests. `search/marks.txt` gives, per job, the suffix collar index, the face size, a cut code per corner and its stars. Code 0 exempts a corner, 1 defers a bevel, and 3 through 6 record the required split or wheel. The ordered and marked ledgers use the five-word format above. The marked stream identifies the precursor collar. The verifier sums multiplicities over exempt corners of the same collar and checks the separate job rows. The replay compares each job's counters and the entire emitted multiset.
* `search/raw.json.gz` holds the unmarked union. The files under `recognition` record every seven-word screening decision. Here `recognition/bases.json.gz` contains the candidates before the common corrected-length test. `large/ten` holds the ring walk, direct maps and the two decagon branches after crown attachment. `large` also holds the continuous octagon test counts, reduced octagons and larger caps.
* In the results directory, `candidates.json.gz` is the disjoint union before the common test. The sorted dart arrays in `bases.json.gz`, `cores.json.gz` and `paired.json.gz` index the bases, ordinary cores and paired bases, respectively. A paired row is a family whose members each have no further ordinary openings.
* Join `parent.tsv` and `counts.tsv` on `kind,index`. The former gives a zero-based index into the full base array. The latter gives the orbit count and the SHA-256 digest of the ASCII Python tuple representation of the full dart array. `orbits.json` records each kind in the same order. For an ordinary row with fixed counts use the sum of its entries divided by its group order. For paired rows use the third component of each fixed-count entry. Octagonal rows contribute one each. The remaining small-core fan certificates follow the small cores in index order in `links/proofs.jsonl.gz`.
* `by_base.tsv` sums each base's contributions after checking the full reduction map. `bases.json`, `cores.json` and `total.json` summarize the three stages. The receipt includes the digest of the per-base table.

For distributed collection, each job directory (`ordered` and `marked` for pass B) contains the generated `table`, `pins`, the optional `marks` for the marked group, and the worker files `run.log`, `run.stats`, `closed.maps` and `hashes`. The hash file uses SHA-256 in the usual two-column format. Keys are `GROUP/table`, `GROUP/pins`, `GROUP/marks` when applicable, and `src/NAME` for each C++ source and header in `worker`. The single-machine `fresh` command builds inputs internally and needs no submitted jobs.

## Combined run

All paths here are relative to the new run directory.

* `receipt.json` gives `task=all`, `traversal` (fresh or assemble), `hexagon_search` (fresh or collect), `stars`, `passes`, `finite_types`, `standards_removed` and `checks`. The latter records both B orbit sums, sign tests and branch audits. The octagon ring count in this audit is the number walked directly. The shared continuous test, including the two dimer models, is recorded in the B component.
* `parts/B` and `parts/five-bases` are complete runs as described above. Their own receipts preserve the provenance of their search trees. B orbit counts and constructors stay in `parts/B/results/17-B`.
* `evidence/23-C6` contains the three-root ledger and marked output under `hex/`, the merged map stream, both screening stages, contributing base and core arrays, and the coverage and development summaries. For distributed collection, `DIR/hex` has the same job format as an unmarked B group, with the three-row root range starting at zero. A distinct input digest includes the extra mixed-collar fold tests.
* `results/passes.tsv` has one row per owner in the input order. The third column gives the standard members removed at that pass, with each family parameter in parentheses. Only members whose words belong to this search alphabet appear.
* For each pass except B, `results/PASS/types.jsonl.gz` is a sorted stream of complete finite maps, each encoded as in the fresh triangle case above. There is no header, including for the freshly generated decagon stream. The checker compares whole arrays. A different compressed byte representation of the same stream is immaterial.

The four standard families have unbounded parameters. Their input descriptions and the constructor in `maps.py` specify the infinite part separately. The finite computation assigns passes by the first face word on the final unmarked map. A word used on an intermediate ancestor does not determine the pass.
