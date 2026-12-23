# Marked odd faces

The driver runs `run.py` for Passes 11, 9 and 7. It then runs `ambient.py` to justify the exclusions used by Passes 10 and 8. The ambient calculation is a separate proof obligation. It contributes no candidate records.

## Pass-specific calculation

1. `domain.py` forms cyclic vertex words of lengths 3 through 5 using exactly the sizes 3 through the pass number. It tests positive angular defect and the strict polygon inequality in integer angle units. Rotating a word or reversing its direction preserves its type.
2. `geometry/corona.py` tries each trivalent seed on each possible marked odd face of size at least 7. The seed fixes the first fold up to reflection. The 512-bit Arb calculation follows every permitted continuation around the marked polygon. It excludes a seed only when all branches fail. A resource limit or an undecidable arithmetic test retains the seed. `geometry/face_cycle.py` then repeats the rational edge-compatibility and closed-walk tests to a fixed point. All of these reductions are recorded in `link-domain.json`.
3. `geometry/prove.py` checks that the retained marked words fit the cases covered by the odd-face argument. Every process receives the generated word list, including all unmarked cap words, through its initializer. No vertex table, previous interval database, catalogue or count is bundled with the solver.
4. The driver checks adjacent equal side faces by finite propagation. It distributes dyadic intervals for the triangular and mixed collars over worker processes using compiled FLINT real-ball arithmetic. Each interval result is committed by the parent process. On resume, the parent traverses the partition from the initial level again, using the stored decisions from this computation. The database is bound to the mark, the source, the FLINT versions and the full word list.
5. At depth 44 for 7 or 46 for 9 and 11, unresolved intervals remain open. For 7 the additional re-marking argument can close these intervals by examining all remaining templates and forcing incompatible adjacent heptagons or too many distinct heptagons for the available angular defect. [Closed-kernel lemma](closed-kernel.tex) explains the strict sign test used to exclude both orientations.
6. Only when the proof closes does the code construct the prism, antiprism and independent sets of augmented sides up to dihedral symmetry. `maps.py` removes labels and orientation, and the exporter checks that every output has the requested maximum face size and distinct canonical ID.

The pass folder contains `summary.json`, `marked-configuration.json`, `link-domain.json` and `proof/nN/` with `coverage.sqlite` and `result.json`. A complete pass also publishes `candidates.jsonl`. An open proof does not publish a partial list as a census.

## Why Passes 10 and 8 can omit odd faces

A proof with maximum 7 alone cannot rule out a heptagon in a body containing an octagon. There may be additional faces in the cap even when the words at the marked heptagon are unchanged.

The separate ambient step checks the bindings of the current Pass 7 and Pass 9 reports. It derives the complete word lists for maxima 8 and 10 and checks containment of the former in the latter. It then repeats the **entire** proof for each mark 7 and 9 with the maximum-10 list in every cap and collar. The ambient intervals have their own databases. The step requires that these proofs close, leave the same constructions as the respective odd passes, and that each construction have maximum exactly its mark. This rules out heptagons in Pass 8 and both heptagons and nonagons in Pass 10. For the full census the driver performs this calculation before constructing either reduced even-pass word list.

The ambient folder records both domains and the two proof reports. The summary records their relative paths and hashes, the input hashes and the excluded sizes.

## Scope

These calculations assume the mathematical reduction to the indicated collar and cap cases, the parity and curvature arguments and the exhaustiveness of the geometric tests. The proof reports therefore retain the provisional designation. A successful candidate-file audit checks export integrity. Independent mathematical review of the reductions and interval methods is a separate step.
