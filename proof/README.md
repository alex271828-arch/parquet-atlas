# Reproducing the parquet census

Copy the directory `proof` anywhere. Run commands from its parent. The complete computation needs only the code, [mathematical inputs](input) and the dependencies below. It reads no Atlas data, historical scripts, deposited counts or prior map lists.

The mathematical notes identify the hypotheses of each calculation. In particular the large-face reductions and the fan and opening theorems are inputs to the finite search. Reproducing the arithmetic and the search does not by itself prove these theorems.

## Set up once

Use Python 3.10 or 3.12 and a C++20 compiler with 128-bit integers, such as Apple Clang on macOS or GCC on Linux. The search uses POSIX processes and shared memory. For Windows use a Linux environment. Set `CXX` to override the default `c++`.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r proof/requirements.lock
```

Substitute `python3.10` on a Python 3.10 installation. Each task can now run offline. Keep assertions enabled, choose a new output path and adjust `--workers` to the machine. The default is four. Intermediates and compiled code use temporary storage. The driver publishes the requested directory only after success. An interrupted computation leaves a sibling directory ending in `.partial`. That directory cannot resume the search.

## All 28 passes

Generate the census from scratch with one command.

```sh
.venv/bin/python -IBu proof/run.py fresh --task all --workers 32 --out build/all
```

Read `build/all/results/passes.tsv` for the finite totals and the standard examples removed in each pass. The complete result also includes one canonical map per finite type outside B, and every B construction family with its opening rule and orbit count. The program never needs to write out all of B. `build/all/receipt.json` records the sum, the pass totals and the subsidiary checks.

1. **Mixed words before B.** [early.tex](early.tex) proves the prism and slab reduction for all sixteen passes. [collars.py](collars.py) checks the variable folds and outer links. [early.py](early.py) checks even runs, constructs witnesses and takes the unmarked union. Each map belongs to its earliest complete word. To run this part alone, use `python3 -IBu proof/early.py` from the package root. The output gives the K interval counts, the construction totals and the counts by pass. The combined run also writes the complete canonical arrays.
2. **Remaining labels.** [bounds.py](bounds.py) and [odd.py](odd.py) check the angle inequalities and finite odd-face cases of the [large-face argument](large.tex).
3. **B.** [pass_b.py](pass_b.py) develops angular bases, tests cores and counts openings. It preserves the unfiltered decagon bases and the seven-word angular maps for use in two later passes.
4. **Largest remaining equiangular face.** [large.py](large.py) exhausts the section caps for 20, 16 and 12 and the anchored and exceptional octagon cases. [ten.py](ten.py) and [hexagons.py](hexagons.py) use the shared searches **before** selecting descendants by their final words. The hexagon calculation also covers three unmarked roots omitted from the B traversal.
5. **Last five words.** [five.py](five.py) develops all five together. The terminal triangular pass also has an independent small control.
6. **Reconciliation.** [reconcile.py](reconcile.py) checks the owner of each explicit map and sums the disjoint B rows. Standard examples are removed on the finished map. The [enumeration guide](census.tex) explains the disjointness argument.

Execution order follows data dependencies. The two largest components are computed first. Individual components can also be built separately as below. To reuse two successful runs, choose fresh output space and use

```sh
.venv/bin/python -IBu proof/run.py assemble --task all --workers 32 --pass-b build/B --five build/five --out build/all
```

Assembly copies and verifies both components. By default it computes the extra hexagon roots itself. The optional `--jobs DIR` selects separately completed hexagon worker jobs under `DIR/hex`. A fresh run rejects component and job inputs.

### Verify the combined package

Use the verifier from the same revision as the run. The [earlier certificate ZIP](../release/README.md#frozen-test-package) uses the former eight-group search and needs its matching source ZIP. For a new assembly with an existing B component, regenerate the five-word component with the command below.

```sh
.venv/bin/python -IBu proof/check.py build/all --workers 32
.venv/bin/python -IBu proof/check.py build/all --workers 32 --replay
```

Choose one command. Both check the certificates, repeat the finite constructions, compare the full sorted map streams and recompute the totals. The first trusts the search ledgers for discarded branches. The second also re-executes every C++ enumeration and compares each ledger and sorted traversal output. Replay uses the same search implementation. For the record layout see [formats.md](formats.md).

### Compare the construction families with the passes

[catalogue.py](catalogue.py) implements Algorithm 14.2. For a verified combined census run

```sh
.venv/bin/python -IBu proof/catalogue.py build/all --by-core comparison.tsv
```

This uses only the portable proof directory and the combined census. To check the same comparison directly from the repository's deposited records, run

```sh
.venv/bin/python -IBu proof/catalogue.py
```

The second command uses the pass records in `results/` and regenerates the 32 finite maps of passes 18–20 with `large.high`. Neither command reads the family tables, the Atlas or historical files. Both use four workers by default. Use `--workers N` to change this. The optional `--by-core FILE` creates a new tab-separated file and refuses to overwrite an existing one.

1. The panel count and the count of tips and bevels are necessary conditions from Chapter 5. The program checks that the selected **types**, counted with their pass contributions, exhaust exactly the independently proved totals of Family 1 and Families 2–5. It groups by complete canonical arrays. Digests serve as indices only.
2. For each remaining core the program computes the completed contact graph. It enumerates every subset of the original contacts modulo the full map group, including reflections. It tests positive lengths on one representative per orbit. A core with no contacts already witnesses its empty opening.
3. The program requires the two counts to agree **on each core**. In the output, `D` is the sum of the pass-17 column `B` and the later passes. `O` is the number of opening orbits left after the length test. The seven families give 4,166 cores, 112,244 subsets, 60,121 orbits and 4,134 exclusions, leaving 55,987 types.

This comparison checks the construction rule against a census. It does not repeat the searches establishing that census.

## Pass B

[The mathematical guide](pass-b.tex) describes the root cover, the geometric inputs and the two inverse constructions. A type must contain the word B = 36666 and use only the residual alphabet starting at 17-B in [order.tsv](input/order.tsv). No earlier list of bases or types is needed. The search takes the two largest trees in sequence on a single machine. Expect long pauses while a few expensive roots finish.

```sh
.venv/bin/python -IBu proof/run.py fresh --task B --workers 32 --out build/B
```

Read `build/B/receipt.json` for the totals and `build/B/results/17-B/by_base.tsv` for the complete table of families. The count identifies reflections. It uses exact orbit counts and a rule for generating the members of each family. This avoids writing a giant stream of individual descendants.

1. [pass_b.py](pass_b.py) generates the seven-word collar menu. [angular.py](angular.py), [domains.py](domains.py) and [the worker](worker/worker.cpp) handle two complementary searches. One roots at the first eligible hexagon or B collar. The other marks a precursor of B and allows three deferred hexagon collars. The worker matches vertex stars and propagates constraints. It tries both adding a star and identifying exposed half-edges. [screening.py](screening.py) checks the resulting maps. A flat witness must pass the exact link test.
2. [b_surface.py](b_surface.py) implements the shared walk around a larger face. [b_caps.py](b_caps.py) handles the octagonal and large-cap branches. [decagon.py](decagon.py) handles single and paired decagons. The crown, continuous decagon and planar-section lemmas are mathematical prerequisites. The octagonal continuous-fold check runs in the program.
3. [pass_b.py](pass_b.py) tests the combined candidates with corrected edge lengths. [reduction.py](reduction.py) reverses the map reductions. [b_inverse.py](b_inverse.py) checks the parents, verifies core fans and counts openings modulo the full map group. Paired decagons contribute directly by bevel choices. [phase.cpp](phase.cpp) accelerates the linear tests. [phase.py](phase.py) checks its witnesses by integer arithmetic and handles large systems and overflow with arbitrary precision. Reconciliation requires a positive count on every row and a descendant of every surviving base.

### Verify pass B

Choose one of the following commands. The first verifies the emitted maps, charge coverage and completion ledgers, checks the supplied geometric witnesses, regenerates the larger branches and recomputes all inverses and orbit counts. It trusts the ledger for rejected branches of the two seven-word trees. The second also repeats those trees and compares every ledger and sorted map stream. Replay uses the same C++ worker. Neither command needs the original worker directories.

```sh
.venv/bin/python -IBu proof/check.py build/B --workers 32
.venv/bin/python -IBu proof/check.py build/B --workers 32 --replay
```

A distributed calculation can be assembled with `run.py collect --task B --jobs DIR --workers 32 --out build/B`. It regenerates the worker inputs locally, checks the submitted input and source digests, then runs the same postprocessing. See [formats.md](formats.md). The receipt distinguishes a local traversal from collection.

### Materialize examples

From the parent directory of `proof`, use the environment above to run the following Python code. The example returns canonical labelled dart arrays, with one representative per type. The index is zero-based within the chosen kind in `counts.tsv`. Set `paired=True` for the paired-decagon rows. Enumerating a large family in full can take much longer than counting it.

```python
from pathlib import Path
import sys

sys.path.insert(0, str(Path("proof").resolve()))
from b_inverse import examples

folder = Path("build/B/results/17-B")
print(examples(folder, index=0, limit=1))
```

## Five-word enumeration

The task `five-bases` covers the last five passes jointly. The face words are Z = 3366, P = 55555, A = 3636, R = 4444 and T = 333. The computation starts with these words and the reductions in [lemmas.tex](lemmas.tex). It produces the canonical map and one chain of ancestors for every type. Remove standard family members **after** development.

```sh
.venv/bin/python -IBu proof/run.py fresh --task five-bases --workers 32 --out build/five
```

The inputs are [order.tsv](input/order.tsv) and [five-order.txt](input/five-order.txt). The second file orders all collars. The generator and verifier independently require a permutation of the derived list. Each of the 4,862 collars starts one search with all thirteen charge budgets. Mark a face carrying the least collar present in a map, forbid earlier collars and keep ties until the mark is erased. This also covers the last rectangle and all trapezoid stars without separate geometric exclusions.

On 32 Linux workers the full computation took 6 minutes 48 seconds, including 98 seconds in the compiled search. A full replay took 5 minutes 32 seconds. The 9,040 distinct candidates yielded 410 contributing angular bases, 1,169 ordinary cores and 6,325 types including six standard examples. See [formats.md](formats.md) for outputs.

### Verify the five-word enumeration

```sh
.venv/bin/python -I -B proof/check.py build/five --workers 32
.venv/bin/python -I -B proof/check.py build/five --workers 32 --replay
```

Choose one command. Both regenerate the menu and fold tables, check complete coverage of the ordered collar list, validate all emitted maps and recompute the geometric decisions and ancestry with the supplied certificates. The first accepts the search ledger for branches with no output. **Use the second for a full repeat of the enumeration.** It traverses the rejected branches too and requires agreement on each ledger and sorted stream of marked maps. Replay shares the worker implementation with generation.

A distributed computation may instead be assembled with `run.py collect --task five-bases --jobs DIR --workers 32 --out build/five`. This mode reads one complete worker directory under `DIR/all`, checks input and source digests, then performs the same map and geometry stages. The receipt records the mode. A full replay can verify such a result on one machine without the original jobs.

### Where to read the five-word argument

1. [angular.py](angular.py), [belts.py](belts.py) and [domains.py](domains.py) form the collar list and compute fold domains. [check.py](check.py) independently constructs marked walks, checks closed circuits and verifies that every collar starts a search.
2. [worker.cpp](worker/worker.cpp) grows vertices from a least marked collar. It accounts for every donated subtree. [compare.hpp](worker/compare.hpp) bounds folds by comparison with certified reference links. [domains.hpp](worker/domains.hpp) tries interval subdivision during growth and keeps a branch whenever the test is inconclusive. [angular.py](angular.py) checks the resulting stars, owners and charges. [maps.py](maps.py) takes the union over unmarked maps, identifying reflections by comparing complete dart arrays.
3. [screening.py](screening.py) and [unit_metric.py](unit_metric.py) test the angular maps. [reduction.py](reduction.py) reverses the contractions, tests each core and opens it. [links.py](links.py) and [phase.py](phase.py) support the geometric tests. [five.py](five.py) assigns the final counts. A base contributes only if a descendant survives.

## Smaller controls

Both commands below use just the Python standard library and the pass order. Each also runs [bounds.py](bounds.py) for labels 3 through 60 and invokes the checker before publishing the run.

```sh
python3 -I -B proof/run.py fresh --task C3 --out build/c3
python3 -I -B proof/check.py build/c3
python3 -I -B proof/run.py fresh --task five-menu --out build/roots
python3 -I -B proof/check.py build/roots
```

The triangle pass is included in the five-word result. Pass B has its own task above.

---

# Verify the deposited classification records

This optional operation belongs to the full repository. The original checker and its comparison values live in `release/snapshot.py`. A fresh computation never invokes it. Without a run directory the command below selects the deposited records.

Keep these directories together after extracting the package.

```text
proof/
    check.py
    input/
release/
    snapshot.py
results/
    inventory.tsv
    tables/
    ...
evidence/
    inventory.tsv
    ...
```

From the directory containing the four folders run

```sh
python3 -I -B proof/check.py --evidence
```

On Windows the equivalent command is `py -3 -I -B proof/check.py --evidence`. Use the name of your Python interpreter if it differs. The optional flags isolate Python from user packages and suppress bytecode caches. For a results-only check omit `--evidence`. There is no need to compile the earlier search engines or to extract the historical ZIP files.

## What the snapshot check establishes

* File sizes and SHA-256 digests match each requested inventory. The 19 mixed face words agree up to symmetry with the mixed words in the pass order. The constant seeds and the polygon angle sums are checked separately.
* The tables agree on the 28 passes, 13 families, 232 subdivisions, 7,322 ordinary core identifiers and 66,948 later map identifiers.
* B base and core identifiers, parent coverage, both branch totals and the ordinary-core counts reconcile. With evidence enabled, the recorded group fixed counts give the recorded orbit counts.
* The five-word records agree with the ancestry and finite selections. The larger-face streams agree with the supplied map index for the decagon, octagon and hexagon. With evidence enabled, the checker verifies the size of the recorded five-word menu, the validity of its priority list, the supplied zero open-root count and the empty undecided list.

A successful check is a consistency result for this snapshot. It does not derive the searches from the axioms, establish that every rejection is justified, independently recognize every standard solid or certify all geometric realizations. In particular, the absence of open roots in a stored summary is a recorded outcome.

See [formats.md](formats.md), the [results guide](../results/README.md) and the [evidence guide](../evidence/README.md) for conventions and scope.
