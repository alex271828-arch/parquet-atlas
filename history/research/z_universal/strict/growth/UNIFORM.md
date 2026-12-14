# Pass Z by pentagon-preserving contractions

**Completed census.** See the [whole-pass program and proof](sources/README.md) for the independent search giving 242 cores and 6,202 types. This page records an earlier experiment.

[Two-page argument](../../../../output/pdf/pass-z-uniform-openings.pdf) · [Driver](uniform.py) · [Independent queue](../../../../output/z-universal/strict/terminal-growth/uniform/replay.json) · [Separate control](../../../../output/z-universal/strict/terminal-growth/benchmark/fixed/replay.json)

Keep every pentagon. A source has no three-dimensional proper contraction preserving them all. They can change shape. This definition applies to the entire pass. For this test the unsolved range is R and Z present with d = 12 − p − u from 3 through 9 inclusive. The parameter p counts pentagons and u counts 33333 vertices. The boundary supplies all other branches with p at most 9. No rectangle-specific reduction or selection of boundary families enters this run.

Across the whole recorded pass, 242 maps admit no pentagon-preserving reduction. Choosing one smallest admissible vanishing set in each remaining map uses an additional 93 roots without Z. The longest path in this particular forest has seven steps. [Directed reconstruction](../../../../output/z-universal/strict/terminal-growth/benchmark/directed.json) verified every one of the 5,960 steps. The largest number of copies over one old vertex was two on 5,915 steps, three on 31 steps and four on 14 steps. Use six in a fresh enumeration. This whole-catalogue audit and the forward runs below have different inputs.

## The argument

1. [Test the length cone](../reductions/propagation.py). Force one edge to zero and find the smallest forced zero set by linear separation. Every other edge can be positive simultaneously by addition. Reject if a pentagon is lost or fewer than four area faces survive. Keep minimal sets. Starting anywhere in a minimal set finds it. The code merges compulsory equalities and tries the sinks of the implications since every nonempty zero set contains a sink.
2. [Open a vertex](general_disks.py). The m vertices over it obey m ≤ h+j ≤ 6 by additivity of defect with j pentagon sectors preserved. Every old ray may carry an ordered list of strips. A triangle may lose a corner to a new short base. The outer walk of the vanishing graph consists of these entries. Pair two sides of a hole or attach a whole triangle or quadrilateral. Euler bounds its size. [Match the interfaces](general_join.py), accept only genuine minimal inverse steps with strict convex realizations and identify reflected maps.
3. [Iterate](saturate.py) until no new type remains. Induct on vertex count. A parent outside the test range is supplied independently. A parent inside it has fewer vertices. This argument needs a complete list of sources in the test range. It does not assume monotonicity of d.

The vertices of a genuine map supply a witness to each filtering step. During source discovery [disk budgets](rim.hpp) and angular word compatibility include pairings of two old half-edges, one shared next vertex and two distinct next vertices. No side lengths are prescribed. [Certification](finish_mixed.py) uses exact positive shared lengths and interval exclusion or replayable algebraic witnesses for the folds.

## Reproduction

Use the project Python 3.10 environment and compiler dependencies in [README](README.md). The source census command below is a fresh growth run. Its 32-worker growth stage took 234.833 seconds on the rented machine. Build the 1,862 boundary inputs from the other independent branches with [seed_boundary.py](seed_boundary.py). The regular-faced and corrected conditional-edge classifications supply the maps without Z. The optional screening program is deliberately omitted.

```sh
G=research/z_universal/strict/growth
O=output/z-universal/strict
Z=$O/terminal-growth
W=tmp/z-universal/fresh-uniform
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3.10 "$G/seed_boundary.py" --verify --workers 4
python3.10 "$G/uniform.py" sources "$W/d9" --d 9 --work "$W/build" --workers 32
python3.10 "$G/uniform.py" open "$W/opened" --inputs "$W/d9/fixed-terminal-types9.jsonl" --table "$W/build" --work "$W/parents" --workers 32
```

Use a new work directory after changing the mathematical rules. Otherwise complete parent rows can be reused. The optional [split_parent.py](split_parent.py) distributes one parent over strip-count tuples. It uses the same local disks, joins and verdicts. The zero time limit in the driver means that workers finish their assigned parents. Replaying an output checks the proposal lists, the accepted and rejected maps and every claimed parent. A fresh growth run is needed to check that the enumeration itself omitted no proposals.

```sh
D=$O/growth/d9-complete
S=$D/fixed-terminal-types9.jsonl
python3.10 "$G/finish_mixed.py" --folder "$D" --d 9 --workers 4 --verify
python3.10 "$G/finish_terminals.py" --folder "$D" --d 9 --workers 4 --keep-p --verify
python3.10 "$G/uniform.py" check "$Z/uniform" --inputs "$S"
```

Seven independent sources give 282 types. All 2,144 parent searches finished. The 420 distinct proposals give 275 strict children, 86 flat and 59 interval rejections. This recovers all 54 independently exhausted types at d = 9 and constructs 228 types of the lower deficits. The ordinary census with no restriction on contractions gives three terminals at d = 9. The other four of the seven can lose a pentagon.

## Control only

The following commands use recorded data. The first control adds 78 recorded sources from d = 3 through 8. All 2,438 parents finished. The 646 distinct proposals give 491 strict children, 87 flat and 68 interval rejections. This reproduces all 576 types on the comparison list. The second control applies the contraction rule to the whole catalogue.

```sh
python3.10 "$G/benchmark_sources.py"
python3.10 "$G/uniform.py" check "$Z/benchmark/fixed" --inputs "$S" "$Z/benchmark/archive-fixed.jsonl"
python3.10 "$G/all_sources.py"
python3.10 "$G/fixed_forest.py" --workers 5
python3.10 "$G/replay_forest.py" --table "$W/build"
```

[Whole-pass counts](../../../../output/z-universal/strict/terminal-growth/benchmark/whole-count.json) · [Chosen parent per type](../../../../output/z-universal/strict/terminal-growth/benchmark/forest.jsonl)

**Subsequent result.** The [source census](sources/README.md) now derives every source with R and Z for d = 3 through 8. The 78 comparison sources are distributed as 0, 35, 18, 10, 7 and 8. A further source would require further openings. The [runtime samples](../../../../output/z-universal/strict/terminal-growth/balanced/timing.json) use eight breadth-first reservoirs of width 4,096 per order and deficit. They assess feasibility only.
