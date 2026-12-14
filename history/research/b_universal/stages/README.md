# Pass B in three stages

[Four-page proof](../../../output/pdf/three-stages.pdf) · [AMS-LaTeX](three-stages.tex) · [Base test](support.py) · [Results](../../../output/b-universal/stages/total.json)

Work in the project environment with the [existing dependencies](../README.md#reproduction) and assertions enabled. Run from the project root. The default starts with the residual angle alphabet. The first command includes both C++ vertex searches, the continuous octagon check and the other angular searches.

```sh
python3.10 -B research/b_universal/stages/bases.py --workers 32
python3.10 -B research/b_universal/stages/cores.py --workers 32
python3.10 -B research/b_universal/stages/develop.py --workers 32
```

Results go to [output/b-universal/stages](../../../output/b-universal/stages). IDs start at zero. Maps are sorted canonical arrays of triples giving the corner label, next dart and opposite dart. Both orientations enter canonicalization.

1. [Find bases](bases.py). Generate only reduced candidates in the seven-word, octagonal, decagonal and larger-face searches. The common [linear test](support.py) allows a correction term at each possible cut, and asks whether some face can become B. It never builds a child. The first handoff is [898 bare maps](../../../output/b-universal/stages/bases.json.gz). The number is an upper bound until the descendants certify equality.
2. [Develop a base](cores.py). The sole input is the map file. Restore eligible rectangular bevels, diagonals and wheels. Contract ordinary edges, check the parent and identify isomorphic maps. Each of the 725 unpaired bases gives at least one of the [6,373 ordinary cores](../../../output/b-universal/stages/cores.json.gz). The [173 paired families](../../../output/b-universal/stages/paired.json.gz) are stored as independent bevel choices on their maps. Each valid choice up to symmetry is a core with exactly one type. [Parent indices](../../../output/b-universal/stages/parent.tsv) record the genealogy.
3. [Open the cores](develop.py). Read only the two sets of codes from step 2. Recompute the small strict link certificates. Verify the decagon links and equations, and use the shell and cap lemmas proved in step 1. Check the support of the positive opening variables, impose B, and quotient by all symmetries. Every row must give a positive count. [Individual counts](../../../output/b-universal/stages/counts.tsv) give 30,335,900 ordinary and 22,916,715 decorated types. The default computes exact orbit counts and avoids writing millions of maps.

## One family or one type

These commands develop just the base containing a 20-gon, then count both of its cores. They produce 112 and 7 types. The local core indices in a single-family run refer to the subset.

```sh
python3.10 -B research/b_universal/stages/cores.py --base 574
python3.10 -B research/b_universal/stages/develop.py --dir output/b-universal/stages/base-574
```

To materialize all 112 types of the first of these cores using the full list, or the first two types of a decorated family, run the following after step 2.

```sh
python3.10 -B research/b_universal/stages/develop.py --core 3354 --limit 112
python3.10 -B research/b_universal/stages/develop.py --paired 1 --limit 2
```

Explicit mode traverses subsets in order of size, takes one representative per orbit, constructs the actual face maps and checks their contractions. The limit defaults to one. A large limit can take substantial time and memory. The output is a compressed array named `types.json.gz` in the indicated subdirectory.

## Replaying the searches

The first command also accepts `--seven-work tmp/b-universal/seven/fixed` to audit both completed C++ worker runs and repeat the decoding, screening and all later steps of stage 1. The separate option `--reuse-angular` reuses the seven-word and decagon angular search files already under the output directory. The switch `--use-continuous-lemma` accepts the earlier octagon continuous-fold exclusion as a lemma. None of these options reads a catalogue of descendants.

For this verification the two completed C++ vertex runs were reused. All 23 recorded input hashes were matched to a fresh build. The root logs cover 1,196 completed starts, 274,465,726 nodes and 27,146 marked maps. The decagon, octagon and large-face calculations were rerun. The old list is useful only for the final comparison.
