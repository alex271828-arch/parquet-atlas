# A source census and one opening rule for pass Z

The five maximal face words are T = 333, R = 4444, P = 55555, A = 3636 and Z = 3366. A source, or irreducible core, has no proper three-dimensional contraction preserving every pentagon. Pentagon side lengths may vary independently subject to the face equations. Reflection is identified.

[Paper](../../../../../output/pdf/pass-z-enumeration.pdf) · [AMS-LaTeX](pass-z-enumeration.tex) · [Short account](cores.tex) · [Whole-pass driver](universal.py) · [Cone criterion](cone/criterion.tex) · [Rank bound](cone/rank.tex)

## Completed census

One command runs both stages. The [242 irreducible maps](../../../../../output/z-universal/strict/terminal-growth/sources/cores.jsonl) come from the search on the five face words. The program also derives 123 starting maps without Z from the two external lists. Opening all 365 to exhaustion adds 5,960 types containing Z. The [result](../../../../../output/z-universal/strict/terminal-growth/sources/generation/types.jsonl) contains 6,202 types up to reflection. The [inverse audit](../../../../../output/z-universal/strict/terminal-growth/sources/inverses.json) independently recovers every one of the 17,976 parent–child pairs.

The [ancestry calculation](../../../../../output/z-universal/strict/terminal-growth/sources/ancestry.json) distinguishes 2,524 types reachable only from cores containing Z, 62 with both origins and 3,616 requiring an origin without Z. For openings confined to the pass there are [476 necessary starting maps](../../../../../output/z-universal/strict/terminal-growth/sources/internal-cores.jsonl). These are computed after enumeration.

## Fresh run

Use the project Python 3.10 environment with beautifulsoup4, python-flint, networkx, numpy, scipy, mpmath, sympy and z3-solver, a C++20 compiler with 128-bit integers and a POSIX system. Work from the project root. Use fresh directories. On Linux the 32-worker command is

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Q=research/z_universal/strict/growth/sources
W=tmp/z-universal/new-pass
O=output/z-universal/new-pass
python3.10 "$Q/universal.py" run "$O" --work "$W" --workers 32
```

The program starts with no pass Z maps. It uses the external classification on the alphabet without Z, only for the opening stage. The ordinary and corrected conditional-edge lists are the local files in `research/sde17/patches/source` and the files `parquet-c5-conditional-index.html` and `parquet-c5-conditional-edges.zip` in [boundary-data](boundary-data/). [seed_small.py](../seed_small.py) derives the labelled maps and verifies the proposed conditional edge contractions. The proof is relative to the completeness of that classification.

The output comprises `cores.jsonl`, `generation/types.jsonl`, the per-parent proposal lists, per-wave dossiers and `replay.json`. In a face pair the first array lists vertices in boundary order. The second gives the label at each corresponding vertex. No side lengths are specified. A growth timeout or an unverified geometry is an error. Discard incomplete output after a failed run or explicitly resume the affected stage.

## Three operations

1. **Grow vertex stars.** [C++ worker](../../../comparison/vertex_growth.cpp), [assembly](early.py), [fold propagation](narrow.hpp). The angular alphabet and cyclic words determine the table. Each search starts with the least required collar and tries every admissible partner or new star for one unpaired dart. A true completion supplies all the boundary, face, angle, length and budget witnesses used to prune it. Interval intersections between the two ends of an edge are performed on partial maps. Stopping the propagation after twelve sweeps is safe. The remaining intervals include every real solution. The only purpose of changing root order or grouping deficits is runtime.
2. **Retain irreducible maps.** [Length supports](../../reductions/propagation.py), [independent cone test](cone/criterion.py) and [exact link verification](../pentagon_links.py). The support test may skip a map whose every realization would have a parent. It never asserts existence. Every retained core needs a strict geometry certificate. A shared cache suggests algebraic witnesses, including weak solutions with flat edges. Every reuse checks all Gram identities, ranks and signs. The optional native simplex routine only proposes witnesses. Integer verification in Python is mandatory.
3. **Open vertices until closure.** [Disk enumeration](../general_disks.py), [matching](../general_join.py), [queue](open_all.py). Keep all pentagons. Match the disks across every old edge and face. An elementary opening adds one dimension to the signed length space and admits a signed increment positive on every new edge. Recheck minimality at replay by the independent zero-set test. Iterate until the queue is empty. The same operation applies on both sides of every deficit boundary.

## How the jobs partition the proof

Write d = 12 minus the pentagons and the 33333 vertices. Without R the same Z-rooted worker handles all deficits together. With R the direct worker runs d = 0, 1–2 and 10–12 in three groups. For 3–7 the worker starts at a rectangle, and for 8 and 9 it starts at a pentagon or a face through a 33333 vertex and checks the presence of R at closure. In these seven middle deficits it prunes variations fixing all the open paths and pentagon sides. A second, very small, search without rank pruning covers all disjoint pentagon pairs with R in the same range. Union by the full canonical map. In all other deficits rank pruning is disabled. No completeness inference uses an empirical bound on the number of vertex copies.

[universal.py](universal.py) handles the whole pass. [census.py](census.py) also provides a narrower independent experiment with a boundary from the previously proved strata. Its residual-only opening and reconciliation commands use those strata. The whole-pass driver uses only its growth and extraction routines.

## Checking the result

```sh
python3.10 "$Q/universal.py" verify "$O" --work "$W" --workers 32
```

This replays the saved source witnesses and exact exclusions, checks the parent queue against the proposed children, and rechecks all opening witnesses. To check that every possible proposal was generated one must also regenerate the search. A saved list alone cannot certify absence. Fresh runs can order equal labelled maps differently. Compare sets with the full reflection-invariant serialization in [canon.py](../../../openings/canon.py). The historical catalogue is unnecessary for either command.

## Full map comparison

Once the run has finished, the following command regenerates the proposal set of every parent, including the rejected proposals, using complete canonical serializations for equality. It bypasses cached expansions. A missing proposal, an extra proposal or any conflicting digest assignment stops the check.

```sh
python3.10 "$Q/full_keys.py" "$O" --table "$W/shared" --workers 32
```

The [saved comparison](../../../../../output/z-universal/strict/terminal-growth/sources/full-keys.json) checked 6,325 parents and 6,955 distinct codes. All 18,688 parent–proposal pairs agreed. Of these pairs, 17,976 lead to strict children. Rerunning source discovery additionally requires a fresh whole-pass run.
