# Deposit record

[manifest.tsv](manifest.tsv) lists the byte count and SHA-256 digest of each file tracked directly here, except the manifest itself. Git records the [public Atlas](../atlas/README.md) separately as a pinned submodule. Use `git ls-tree HEAD atlas/site` to read its exact commit without downloading the site. [coverage.tsv](coverage.tsv) compares this snapshot against the design, including work still to be written. [The source index](../history/index.tsv) separately identifies each historical source, including individual ZIP members.

The 81 supporting records currently available occupy about 11 MB. They are tracked alongside the 22 result files so the checker works immediately after checkout. There is no need to recover an earlier build directory.

## Export just the portable records

From a Git checkout, use the command below or the optional shortcut `make package`. It exports the committed files without any Git metadata.

```sh
git archive --format=zip --prefix=parquet-records/ --output=parquet-records-portable.zip HEAD proof results evidence $(git ls-tree --name-only HEAD release/snapshot.py)
```

After extracting the ZIP, open the directory containing `proof`, `results` and `evidence`. Keep the accompanying `release` directory when present. The initial deposit embedded the snapshot check in `proof/check.py`. See the [checker instructions](../proof/README.md). Git, Make and Node.js are unnecessary to check the extracted files.

## Where the geometry enters

Start with the [enumeration theorem](../proof/census.tex) and its hypotheses. The references below are reading material. Neither the generator nor the run verifier reads the historical tree.

| Stage | Geometric arguments | Checks in the package |
|---|---|---|
| Face alphabet | Pryakhin's face classification and preliminary bound on constant labels outside the four series. | The mixed words in the [dictionary](../proof/input/words.tsv) agree with the pass order. Integer angle tests give 333 initial stars. |
| 01–16 | [The prism and slab proof](../proof/early.tex) covers the sixteen mixed words, horizontal supports and first collapse. | [The local tests](../proof/collars.py) compare vertex links and folds. [The enumerator](../proof/early.py) checks even runs and produces 122 prisms and 33 slabs with witnesses. |
| 17 and 23 | The [reduction and inverse moves](../proof/pass-b.tex) use preservation of strict fans, weak-link comparison and uniqueness of the parent. See the [base reduction](../history/research/b_universal/pass-b-bases.tex), [openings](../history/research/b_universal/pass-b-enumeration.tex) and [support argument](../history/research/b_universal/stages/support.tex). | The shared seven-word trees and three extra hexagon roots supply angular maps. The programs check fan and length certificates, develop cores and count descendants in their final passes. |
| Residual labels and 18–22 | The [large-face argument](../proof/large.tex) uses parallel sections and the removal of crowns. See the [residual bound](../history/research/parquet_gj_residual.tex), [decagon closures](../history/research/parquet_c10_closures.tex) and [octagon analysis](../history/research/parquet_c8_pass.tex). | The finite sign and ring tests, cap constructions and orbit selections give the maps for the five largest surviving constant words. |
| 24–28 | The [five-word argument](../proof/lemmas.tex) uses canonical reduction, comparison of spherical links and exhaustive growth from every collar. | The search accounts for all 4,862 collars, develops the 410 contributing bases and removes the six standard members. |

### Earlier sources for the collar calculations

The unified proof uses the face words directly. These historical sources document how the cases were first studied. None supplies cases to the current enumeration.

| Passes | Where to look in the research record |
|---|---|
| 01–05 | [F](../history/research/parquet_f_classification.tex), [J30](../history/research/parquet_heptagon_belt.py), [O and H](../history/research/parquet_one_tilt_closures.tex) and [Hp](../history/research/parquet_hp_classification.tex) |
| 07 | [Mixed octagon belts](../history/research/parquet_octagon_mixed_belts.py), [all-quadrivalent case](../history/research/parquet_octagon_all_quad.py) and [closures](../history/research/parquet_octagon_closures.py) |
| 11–12 | [Right octagon belts](../history/research/parquet_right_octagon_belts.py), [degree five](../history/research/parquet_right_octagon_fives.py), [closures](../history/research/parquet_right_octagon_closures.py) and [house pentagon](../history/research/parquet_pentagon_structure.tex) |
| 13–16 | [K](../history/research/parquet_k_classification.tex), [G](../history/research/parquet_right_heptagon_classification.tex), [S](../history/research/parquet_symmetric_hexagon_classification.tex) and [W](../history/research/parquet_acute_heptagon_classification.tex) |

The [porting plan](../planning/PLAN.md) predates the common proof for 06, 08, 09 and 10. The mixed nonagon is now covered by the angular test in `even_arms`. The exclusion of the constant nine-gon is a different calculation.

## Portability checks on the new computations

The original C3 and five-menu controls ran from an unrelated working directory on macOS arm64, with only the eight Python files and the pass order in a renamed, read-only directory. Python 3.10, 3.12 and 3.14 ran with isolated imports, no bytecode writes, an empty executable search path and no prior results. Both tasks produced byte-identical output across these interpreters. The triangle run including verification took under a second. The collar run including verification took about 16 seconds on one core. A removed sphere, a displaced center, missing cap evidence and a changed edge mask all triggered rejection. The five-word search extends this test to Linux.

### Five-word search

A single traversal from all 4,862 collars visited 3,469,630 nodes and produced 18,451 marked maps, giving 9,040 distinct candidates. On 32 Linux workers the computation took 407.6 seconds including geometric certification and development. A second machine repeated the search with full replay in 332.3 seconds. Every root ledger and the sorted marked outputs agreed. The complete arrays of 410 contributing bases, 1,169 ordinary cores and 6,325 types, together with the ancestry table, agree with the earlier computation. The two search orders have different intermediate candidates.

The [current mathematical description](../proof/lemmas.tex) supersedes the five-word search in the earlier guide. Use the original verifier with any saved eight-group run. The stored historical evidence and catalogue remain unchanged.

#### Earlier eight-group tests

A fresh distributed run generated the menu and exact pin transports from the two text inputs, split eight groups across two Linux machines with 32 workers each and assembled the result on macOS arm64 and Linux x86-64. The worker times summed to 1,114 seconds. Seven groups ran in parallel with the 842-second last-rectangle task. These times exclude setup, screening and development.

A second traversal used a read-only source copy and the single `fresh --task five-bases` command. With 32 Linux workers it took 24 minutes 54 seconds from invocation to the receipt, including compilation, screening and development. Both traversals agreed on all 4,504 job records, all 21,623 marked maps and the 8,814 distinct angular maps. Both returned 410 bases, 1,169 ordinary cores and 6,325 types including standards, with no unresolved cases. The single-machine run began before the witness formatting change below. Applying the same conventions to its 8,814 screening and 1,305 core records reproduced the final witness data exactly.

The first 4,436 jobs also ran under Apple Clang with four workers. All per-job counts and sorted marked maps matched GCC on Linux. The first seven rectangle jobs and the three groups without rectangles reproduced the Linux ledgers and maps with undefined-behaviour sanitization on macOS. Dropping a group, shortening its range, duplicating a menu entry, dropping a ledger row, losing a marked output or corrupting any of three completion fields was rejected for every group. The separate C3 control reproduced the seven finite triangular types.

The two platforms verified one another's geometric certificates. After fixing common signs for integer relations and a common frame and flip order for the unit-metric hints, all 32 output files agreed byte for byte after decompression, including the two streams of geometric certificates. The raw, base, core and type sets matched the earlier enumeration when compared as complete canonical arrays. The ancestry tables were byte-identical. No part of this comparison enters generation.

### Pass B

The two C++ trees ran from regenerated tables on separate 32-worker Linux x86-64 machines. The ordered tree took 2,518.05 seconds and the marked tree took 1,487.29 seconds. Each used all 32 workers. Together they completed 1,196 jobs with zero unfinished roots, visiting 274,465,726 nodes. The 27,146 emitted maps gave 7,476 distinct maps after unmarking. Comparing against the historical trees afterwards showed agreement on each root's counters and the full multisets of emitted maps, omitting timing and process assignments.

Using the extracted, read-only proof package on macOS arm64, Python 3.10 collected the two fresh jobs with eight local workers. It regenerated the worker inputs, verified the source and table digests, then ran the screening, all larger-face searches, inversion, fan checks and orbit counts in 330.64 seconds including compilation and input checks. This was a distributed calculation. The two worker times overlap, and the collection time is separate. The 1,046 candidates yielded 898 contributing angular bases. The 725 ordinary bases gave 6,373 cores with 30,335,900 types. Another 173 bases with adjacent decagons contributed 22,916,715 types directly.

Every canonical base, core and paired array, the full parent and count tables and the total file matched the six deposited B outputs byte for byte. Each of the 91 decagon ring decisions agreed. The portable log also stores the full word on 14 continuous rings identified only by number in the earlier log. A separate summation of the group fixed counts and a join through the parent table returned 53,252,615. Tests on disposable copies rejected a zero count, a wrong parent and a missing orbit row. Sample types from every contributing branch contracted back to their bases.

On Linux x86-64, Python 3.12 ran the checker on a new read-only extraction of the portable proof and the macOS records, from an empty working directory. Verification took 535 seconds. It reconstructed the seven-word inputs and map union, rechecked the link decisions including 5,544 strict small-core fans, regenerated the larger branches and checked the parent, count and orbit tables. This check consumed the freshly completed seven-word ledgers. It did not run those two trees a second time. The `--replay` option is available for that purpose. All checks passed with no open roots or unresolved cases, conditional on the geometric lemmas in [the guide](../proof/pass-b.tex).

The shared C++ worker also reproduced the five-word task in full replay mode on Linux, including rejected branches. On macOS, Apple Clang reproduced the five-word prefix of 4,436 jobs and both B modes passed small runs with undefined-behaviour sanitization. Negative controls rejected missing jobs, missing marked maps, incorrect coverage masks and unfinished charges.

## Portability checks on the initial deposit

All 115 packaged files were extracted to a different directory with spaces and non-ASCII characters. Their bytes were checked against the checkout. Files and subdirectories were made read-only. From a separate working directory, isolated Python 3.10, 3.12 and 3.14 on macOS produced identical successful outcomes with an empty executable search path. No Atlas, historical tree or previous search directory was present in the exported package. An altered CSV in a disposable copy triggered rejection. The results-only check also passed with the evidence directory removed.

Text and decompressed record contents were scanned for local installation paths, machine identifiers and server addresses. Relative provenance strings in the inventories are informational. The test does not claim execution on other operating systems.

## Combined run

The [combined computation](../proof/README.md) takes the mathematical inputs in [the enumeration note](../proof/census.tex). It records every finite type outside B as a full unmarked dart array. B uses construction families with verified orbit counts. The order of passes partitions the output by the words of the finished facets. A separate allocation to the 13 Atlas families and 232 subdivisions is in the snapshot.

The 155 earlier arrays agreed with the prism and slab data after canonicalization. Repeating this part with the even-run test enabled on Python 3.10 and 3.12 gave byte-identical decompressed map streams for all sixteen passes. In the higher constant passes the sign tests, ring and cap searches were performed without the historical lists. The fresh decagon run also succeeded in isolation from a read-only copy of the proof directory. A second execution reused the preselection decagon stage in B. The two lists agreed on the 49,239 maps including the four standard members.

For hexagons the additional three roots were generated from a restricted table. The mixed-collar inequality needs a strict reduced fan, but makes no assumption of positive lengths on its base. Together the roots took 340 seconds with two workers on macOS, 113 seconds with 20 Linux workers and 95 seconds with 32 Linux workers. All three reached 6,678,430 nodes and 56 marked outputs. These are traversal times only. The two-worker and 20-worker streams agreed after sorting. An auxiliary traversal without the mixed-collar restriction reached its 1,800-second limit with one root unfinished. Only the completed traversals with the proved restriction enter the count.

The combined driver supports a fresh build and assembly of existing component calculations. The test assembly began with the B and five-word runs described above. It rechecked their results, computed passes 01–16 and 18–23, and verified the separate hexagon jobs against freshly derived worker tables. The extra Linux test recomputed the top-level enumeration, including the three hexagon trees, with a relocated, read-only source directory. The component checks on that machine were run separately.

Negative controls included losing or duplicating a type, changing a map stream, changing the ordinary B sum, claiming a collected component was fresh, omitting components, removing a hexagon ledger row or a marked output and marking a hexagon job incomplete. The relevant checks rejected each case.

### Comparing a fresh census with the deposit

This additional regression uses the full checkout, including the early Atlas data. Run it only after a combined run is available.

```sh
git submodule update --init -- atlas/site
python3 -IBu release/snapshot.py --evidence --compare build/all
```

All 28 lines of the pass table agreed. The comparator rebuilds the 155 earlier dart arrays from the Atlas incidence data and angles. It also checks the 66,948 later map identifiers, their owners and the six B files. No deposited records are used by `run.py` or by `check.py` when a run path is supplied.

The macOS assembly took 14 minutes 5 seconds with seven workers, excluding the prior production of the two components and the extra hexagon jobs. The Linux check of the B and five-word components took 9 minutes 11 seconds and 6 minutes 1 second respectively. Recomputing the combined outputs on Linux, with the three additional searches run locally, took 9 minutes 54 seconds. All 44 records outside the two copied components agreed after decompression, apart from the stated difference between generating and collecting the hexagon jobs. These timings do not measure an uninterrupted fresh run of the full proof.

### Frozen test package

The two archives below predate the single five-word search. Use the checker inside that source archive with its matching certificates. Extract them to the same directory, follow [the installation instructions](../proof/README.md), then run `.venv/bin/python -IBu proof/check.py all --workers 8` there. This keeps the evidence separate from the inputs. The shorter test checks the ledgers and reconstructs the outputs. Add `--replay` to regenerate the discarded branches too.

| File | Members | SHA-256 |
|---|---:|---|
| `parquet-census-proof.zip` | 46 | `175cf363dacf27702bd9d7872984ca57a91ceac1498f37fc86a4e9b2047cd3ff` |
| `parquet-census-certificates.zip` | 110 | `b595cb30e0c87c4bf28d1a5aefa719f39dcad230a357b3e7b2619ce9b555e132` |

The source archive contains the proof directory, omitting only the checkout-specific part of its README. The certificate archive includes both component receipts and all three extra hexagon jobs. The reference run has mode `assemble`. Both of its component searches came from independently generated jobs. The eight-worker verifier ran on read-only files from an unrelated working directory on macOS. Only the reference checks use the old catalogue. No Atlas family assignments are derived by the fresh run.

The initial certificate check took 13 minutes 6 seconds. After adding the common even-run argument, the second check took 13 minutes with the executable files and inputs of that version. Both verified all 28 passes, the separation of standard families and the same 53,319,718 total. Neither timed check used `--replay`.

That archive adds the complete collar checks for passes 01–16. From the directory containing the extracted proof run `python3 -IBu proof/early.py` after installing the locked dependencies. A standalone Python 3.10 run took 54 seconds on one core. With Python 3.12 a read-only extraction in a new directory reproduced and compared all 155 canonical records in 46 seconds. The two executions agreed on the resulting map sets. The new regression covers the early passes. The full verifier timings above refer to the earlier source version.
