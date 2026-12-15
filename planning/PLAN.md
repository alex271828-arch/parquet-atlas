# Parquet polyhedra · repository plan

> This is the original design. For current commands see the [proof package](../proof/README.md). The [test record](../release/README.md) lists the geometric inputs and the checks completed. Some planned modules have been combined.

Proposed home **alex271828-arch/parquet-atlas**. This is a design for a clean distribution. Paths under `proof/` describe the intended implementation. Numerical values below are comparison values from the existing project. No new enumeration is claimed.

**A reader should need two commands.** The first regenerates the classification from the mathematical inputs in a clean directory. The second checks the supplied evidence and lists any work that still requires a search replay.

```sh
python -IBu proof/run.py fresh --task all --workers 32 --out build/fresh
python -IBu proof/check.py build/fresh --workers 32 --replay
```

The public proof has one driver, one checker and one compiled worker. Twelve importable Python modules correspond to mathematical parts of the argument. A new belt, exceptional case, parallel job or family contributes a row, witness or lemma within its part. It gets no private run script.

## 1. Read the proof by lemma

| Module under `proof/` | Responsibility | Chapters |
|---|---|---|
| `maps.py` | **Spherical maps and words.** Parse directed words and complete darts, check the sphere, recognize all four standard families, and canonicalize under every root and both orientations. Return full keys and stabilizers. | 1, 3, 7 |
| `geometry.py` | **Local tests and realization.** Strict links and complete fold domains, exact edge balance and interval subdivision. Verify fans, coordinates, support and dissections at the realized lengths. Keep the hypotheses of the realization theorem explicit. | 2, 7 |
| `belts.py` | **One collar and rim procedure.** Test rings and full-face layers, all link chains, forced creases and shared sides. Branch on a boundary identification or an attachment. Emit coverage and unresolved handoffs. Include shared broad-alphabet trapezoid and cap tests here. | 7, 8, 11 |
| `bounds.py` | **Which constant faces survive.** Generate the initial stars. On the correct residual alphabet apply the large-face, parity and small-odd exclusions. Keep the two hypotheses distinct. | 7, 9 |
| `early.py` | **The sixteen early mixed words.** Run one word-indexed census. Use the shared one-tilt, first-collapse, wall, roof and slab lemmas. Register every occurrence and prism explicitly. Use all 16 words without importing the grand total. | 8 |
| `large.py` | **Constant faces from twenty to six.** Resolve the six descending alphabets. Provide the large-collar and continuous-fold lemmas also consumed by B. Rebuild broad Z rerootings and three-triangle angular sources before recognition, without importing later classifications. | 9–11 |
| `reduction.py` | **Canonical parents and inverse moves.** Turn a strict fan into its ordinary core and angular base. Restore bevels, diagonals and wheels. Test supports for 3535 openings and certify round trips in either orientation. | 9, 10, 12 |
| `angular.py` | **Common vertex-star census.** Build collars and scopes from words, drive the single C++ worker, check partitions, screen fans and corrected lengths, and decode canonical angular maps. Neither B nor Z is presumed present on a base. | 10, 12 |
| `pass_b.py` | **B by angular bases, cores and openings.** Expose bases(), cores() and develop(). Check future B, disjoint paired bevels, ordinary supports and the 30-contact circulation. Emit compressed descriptors that also materialize an arbitrary orbit. | 10 |
| `five.py` | **The five-word theorem and pass Z.** Expose the same three stages. Implement charge, limited equality and isolated rectangle shortcuts, unit-metric exclusions and the final split Z, C5, A, C4, C3 on complete maps. | 12, 13 |
| `families.py` | **Thirteen construction families.** Define the thirteen sets of controls, inverse recognition, stabilizers and direct orbit counts where justified. Partition remaining cores by completed contact graph and template. Supply the family of each unmarked type or orbit block. | 3–6 |
| `reconcile.py` | **A new proof-to-catalogue join.** From fresh full maps and support descriptors determine standard membership, first face and construction family. Rebuild the entire matrix and classical filters. Never import an old total, viewer, pass register or Atlas mask. | 13–15 |

`run.py` owns scheduling, isolated work directories, the build, packaging and receipts. `tasks.toml` names the functions and all permitted inputs. It is a dependency list, with no case logic. `check.py` imports no generator. Its independent implementation checks the encodings and the arithmetic of the evidence.

**How the modules fit together.** Read the first three as the definitions and local tests. The early and descending passes both use the same rim extension procedure. The two base searches use the same parent operations and vertex growth procedure. Only the alphabet, admissible moves and exceptional lemmas vary. The final pair of modules constructs the catalogue and proves that it matches the pass partition.

**Rule for adding code.** Give a new mathematical case a named function under its lemma and a row in the coverage record. Add a module only if the paper acquires a genuinely separate argument with its own input, conclusion and verification test. A computational shortcut must state the cases it covers and leave the general branch available for checks.

**One worker.** Compile `worker/worker.cpp` once. The three headers isolate interval domains, balance and boundary tests. Represent the ordered and future-marked B traversals and the ordinary and symmetry-reduced five-word traversals as explicit modes. Remove all source patching at run time. Every mode must record its hypotheses, root domain and completion status.

**One input boundary.** Read only the audited face dictionary, order of passes, four parametric series, lemma references and a checked root order. Complete any partial priority list by its complement. Never accept a saved root list as coverage. Derive the 333 initial star words under the stated finite bound and the smaller alphabet under its separate hypotheses. A finite claim in the ledger needs a generating task or a paper proof.

## 2. Order the computations by dependency

The order of ownership in the paper is fixed. A geometric lemma can be proved before the pass that uses it. This distinction prevents circular dependencies.

| Stage | Output and comparison count |
|---|---|
| Words, stars, geometry | Four infinite families for all admissible orders. Recognize prisms, antiprisms, one end piece and the middle section of an antiprism. |
| `early`, passes 1–16 | 155 full maps. One table of words with tilt, shortening, wall, roof and slab arguments. |
| Residual bounds and common lemmas | Prove the large-label and odd-label exclusions. Isolate the cap, dimer and continuous-fold results needed by B and the descending passes. |
| `pass_b`, pass 17 | 53,252,615 types as constructive orbit descriptions. |
| `large`, passes 18–23 | 60,629 full maps on descending alphabets. C20, C16, C12, C10, C8 and C6 give 27, 2, 3, 49,235, 117 and 11,245. |
| `five`, passes 24–28 | 6,319 full maps outside the series. Z, C5, A, C4 and C3 give 6,202, 70, 13, 27 and 7. |
| `families` and `reconcile` | Assign all 53,319,718 finite types to both partitions and produce the classical filters. |
| `check`, paper and Atlas | Verify the evidence. The paper and site consume the same checked tables. |

**Two instances of one construction.** Both `pass_b.py` and `five.py` expose `bases()`, `cores()` and `develop()`. Each stage writes a separately readable product. The shared angular search and inverse operations live in `angular.py` and `reduction.py`.

* **B.** Of 1,046 candidates, 898 bases contribute. The 725 ordinary bases give 6,373 ordinary cores and 30,335,900 types. The 173 paired bases give 22,916,715 singleton cases recorded by their bevel choices. Both branches admit reconstruction of any indexed member. Test corrected edge equations before rejecting an angular base for lack of ordinary positive lengths.
* **Five words.** Start with triangles, rectangles, pentagons, rhombi and trapezoids. Derive 4,862 collars, cover the eight search scopes, and unmark 8,814 candidates. The full chain has 410 contributing bases, 1,169 cores and 6,325 types. Removing six standard types leaves 405 contributing bases, 1,163 cores and 6,319 types. The Z slice has 364 bases, 1,079 cores and 6,202 types. Select at the end, since an ancestor can occur in several selections.

## 3. Reconcile the proof with the catalogue

**Write one new module, `proof/reconcile.py`.** Its inputs are the newly generated incidence maps, the B orbit descriptions, the ancestry relations, the family recognizers and the mathematical specifications. The 28 pass totals and 13 family totals are outputs. The old totals must be inaccessible until this stage succeeds.

1. **`normalize()`** removes all marks, checks maximal facets and cyclic labels, and minimizes the full incidence code over all root darts and both orientations. Use hashes to locate records and full codes to decide equality. Preserve the preimages of each quotient, including repeated decagons and all alternative marks.
2. **`assign()`** recognizes and removes the four series by construction. On every remaining finished type, compute the earliest face in the ordered dictionary and recover exactly one family address. Check that reconstructing the address gives the same type. Log duplicate markings and demand disjoint final owners. Keep pass-local parent numbers separate from global identifiers.
3. **`cross_tabulate()`** builds 13 rows by 28 columns, including zero cells. Sum the pass outputs independently of the family counts, using fixed-point counts where available. Compare the two decompositions cell by cell and save a link to each contribution. Rebuild subdivisions, graph classes, ordinary-core IDs and the later-map index.
4. **`classical()`** selects the constant words, then the additional allowed composite words for coplanar seams with proper vertices. The finite checks are 108 ordinary regular-faced types, including all 92 Johnson solids, and 186 with the permitted seams. These filters never prune the search.

**The large B branch needs a set argument.** Keep the other 67,103 finite maps explicit. For a B orbit block, certify its admissible choices and its group action. Prove that the owner and family predicates are invariant, splitting a mixed block into invariant parts. Count each part by its fixed sets, with an integer quotient. Require a unique inverse or an explicit quotient for overlapping constructions and compare with the explicit part by the same ownership predicates. Neither sample reconstructions nor equal cardinalities prove disjointness.

The column check is **155 + 53,252,615 + 60,629 + 6,319 = 53,319,718**. The row check also accounts for 232 subdivisions, 23 graph shapes, 7,322 ordinary cores and 66,948 later maps. These are different objects. In particular, the global core count need not equal a sum of pass-local counts.

## 4. What still has to be rebuilt

The following are obligations of the proposed port. They should be settled before calling the new distribution self-contained.

| Place | Required change and acceptance test |
|---|---|
| `early.py` | Generate the prisms from the words. Cover non-333 arms of mixed nonagon N in `nonagon_arms()`. The old `parquet_nonagon_square.py` tests the constant nine-gon and belongs in `bounds.py`. Check first collapse through the segment case. |
| `large.py` before B | The old B decagon assembly passes fourteen continuous rings to a geometric result. State and verify the lemma once, with its actual hypotheses, before either use. Also lift the common C8 and larger section arguments. |
| `belts.py`, broad trapezoid collars | Rebuild all needed larger-alphabet rerootings. Inventory the nine trivalent-corner patterns 3333, 3334, 3433, 3434, 4433, 3344, 3443, 4434 and 3444. Record the alphabet and closure proof for each call. A five-word result alone cannot justify them. |
| `large.py`, C10 and C8 | Regenerate both directions of the 320 pivot cases. Link the remaining 91.1 case explicitly to the XYS cap proof. Check the octagon union of 80 and 59 with overlap 32 and 10 additional maps. |
| `large.py`, C6 | For belt 81 generate the full three-triangle angular domain before requiring a B descendant. Compare 2,432 sources, 297 selected cores and 8,555 types. Resolve overlaps with the other hexagon branches by full code. |
| `angular.py` and the worker | Recover both B ranges and every five-word scope. Verify the corrected four-side pentagon test, unsplit controls and root coverage. Bind the new builds to new hashes. |
| `five.py` | Isolate the equality and last-rectangle proofs. Check their restricted hypotheses and fallback. Remove the incidental Johnson web-page dependency from the equality argument. Certify every unit-metric exclusion. |
| `families.py` | Rebuild the thirteen control domains and inverse recognition. Remove the grand-total lookup in the prism code and any viewer-derived verdicts. Check the action on full maps. |
| `reconcile.py` and `check.py` | Write both from scratch. Move `parquet_grand_reconciliation.py` and `parquet_final_pass_matrix.py` to history. Compare historical tables only after the fresh run. |

**Suggested order of implementation.** Freeze the canonical format and test negative fixtures. Port the two three-stage constructions with common lemmas. Rebuild the early and descending censuses, then the family recognizers and reconciliation. Require a clean end-to-end run before freezing manuscript citations.

## 5. What counts as verification

* **Fresh.** Start with the proof-only source and pinned build environment. Hide `history/`, `results/`, `evidence/`, the Atlas, prior work directories and the network. Generate the root sets anew. Cover each by completed tasks, disjoint splits or cited mathematical reductions. Every rejection needs a proof or a deterministic replay route.
* **Check.** The independent checker reads the specifications and produced records. Recompute keys, partitions, side and fold witnesses, group actions, fixed counts and the matrix. Report separately what has been proved by evidence and what still depends on rerunning a search. A receipt or a matching checksum alone never certifies a negative result.
* **Replay.** Repeat a named scope with its prerequisites from source. Where a negative search has no complete rejection certificate, rerun that scope before issuing an exhaustion verdict. A sample is diagnostic only.
* **Fail closed.** Missing roots, unknown signs, unresolved fold cells, absent cap handoffs, positive witnesses lacking tilings, inconsistent ownership, unsupported intervals, interrupted jobs and nonintegral orbit counts all prevent release. Exercise these failures deliberately. Compare normalized results under changes in worker count and traversal order.

The manuscript supplies the general reductions and the meaning of each finite computation. The verifier checks the resulting finite evidence. Publish measured time, memory and storage after a clean run.

## 6. What travels together

| Location | Content |
|---|---|
| `proof/` | 34 files, including the two Python entry points, twelve mathematical modules, one worker with three headers and its build file, specifications, documentation and test data. |
| `paper/` | AMS-LaTeX manuscript and supplement, 15 chapters, 5 appendices, 8 groups of lemmas, 34 plates and 5 generated tables. Include the proof statements and supporting lemmas in the proof-only bundle. |
| `results/` | 82 normalized products, including one receipt per pass and the new reconciliation tables. Track compact results in Git. Put large files in the matching release with a digest if needed. |
| `evidence/` | 226 named members of a downloadable archive. Keep bulky traces out of an ordinary checkout. Never use them as fresh inputs. |
| `atlas/` | Site sources and assets, a build and a consistency check. This is the only directory summarized below the file level. |
| `history/` | A separate archival tree with an index and an optional comparison. Preserve the original relative paths for reviewed sources. No active import, file read, symlink or build target may depend on this tree. |
| `release/` | Manifest and measured resources. Match source, answers, evidence, paper and site to one revision. The release has a top-level checksum file. |

Separate the frozen historical originals even when an algorithm has been ported. Review sources for rights, credentials and private paths before deposit. Archive candidate hashes describe the current local copies only. The migration inventory also includes ancillary dependencies and regenerated caches for audit. It is not an installation list. Authorship, licensing and any permanent deposit ID remain to be supplied at publication.

## Planning files

[Browse the plan](index.html) · [Proposed tree](tree.txt) · [Every proposed file](files.tsv) · [Pass obligations](passes.tsv) · [Family controls](families.tsv) · [Historical candidates](history.tsv) · [Source migration](migration.tsv) · [Legacy worker hashes](worker-inputs.tsv)

The file register names each destination, scope, storage class, action, purpose and local source candidates. Source candidates identify material to read during the port. No import dependency is implied. The proposed commands become usable after the port.
