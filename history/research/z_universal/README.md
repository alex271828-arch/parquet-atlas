# Replaying the pass Z search

The input consists of the face words for an equilateral triangle `T`, a rectangle `R`, a 60°/120° parallelogram `A`, a 60°/120° isosceles trapezoid `Z`, and an equiangular pentagon `P`. A pass Z body contains a trapezoid. Its side lengths are variables.

## Complete census

The [whole-pass driver](strict/growth/sources/README.md) enumerates the 242 cores containing Z from the five face words and builds the 123 boundary maps from the independent classification without Z. A single opening rule gives the [6,202 types](../../output/z-universal/strict/terminal-growth/sources/generation/types.jsonl) up to reflection. See the [paper](../../output/pdf/pass-z-enumeration.pdf) and the [short account with timings](../../output/pdf/pass-z-irreducible-cores.pdf). The sections below record earlier stages of the investigation.

## Canonical angular hierarchy using pass B contractions

The [five-word construction](angular-five.md) runs from the angle words to 410 angular bases, 1,169 ordinary cores and 6,325 types. Of these, 364 bases and 1,079 cores produce the 6,202 pass Z types. The [proof](../../output/pdf/angular-complete.pdf) uses two earlier geometric lemmas and an exhaustive search with no previously enumerated maps. The [full-code comparison](../../output/z-universal/angular-complete/five-comparison.json) runs separately.

The earlier [angular.py](angular.py) experiment below extracts its input from the established catalogue.

Run these commands from the project root in the same Python 3.10 environment.

```sh
python3.10 -B research/z_universal/angular.py extract
python3.10 -B research/z_universal/angular.py develop
python3.10 -B research/z_universal/angular.py check
```

- **Extract** contracts each of the 6,202 known types to its ordinary core and then to its angular base. The 242 irreducibles in the original proof are defined by a different contraction.
- **Develop** reads only the [364 bare bases](../../output/z-universal/angular/bases.json.gz). It restores bevels, diagonals and wheels, checks strict links and opens matchings of eligible contacts between triangles. Each participating triangle becomes a Z. The empty matching is permitted when the core already contains Z. Exact positive length tests and full automorphisms give [1,079 cores and 6,202 types](../../output/z-universal/angular/development.json). The [ancestry table](../../output/z-universal/angular/ancestry.tsv) indexes the sorted, reflection-invariant dart codes from zero.
- **Check** compares all three sets of full codes with reductions of the catalogue. It also compares the [base and core overlap](../../output/z-universal/angular/comparison.json) against the three-stage pass B results.

## Enumeration by inverse contraction

The [standalone generator and instructions](openings/README.md) enumerate all 5,216 pass Z types with twelve pentagons and five-acute apices combined. The [five-page proof](../../output/pdf/pass-z-equality-enumeration.pdf) explains how to invert the four-source reduction. The [comparison](../../output/z-universal/openings/comparison.json) with the old catalogue is separate from generation.

## Strict inequality without rectangles

The [strict-case generator](strict/README.md) independently reproduces all 50 recorded maps in this branch. The [paper](../../output/pdf/pass-z-strict.pdf) proves exhaustion for the ten pentagon-free types and the 27 types with a pentagon and only apices off pentagons. The [thirteen-exception theorem](../../output/pdf/pass-z-roofs.pdf) proves that the ten roofs, the triangular frustum and the two pentagonal joins exhaust the class containing both a pentagon and a free nonapex. The [proof guide](strict/roofs/README.md) identifies the arguments and small interval checks.

## The first two deficits with rectangles

For $d=12-p-u$ the [rectangle proof](../../output/pdf/pass-z-rectangle-strips.pdf) excludes $d=1$ and completes $d=2$ with rectangles. The [replay](strict/rectangles/README.md) constructs [all 103 types](../../output/z-universal/strict/rectangles/types.jsonl) up to reflection, with 100 single rectangles and [three longer strips](../../output/z-universal/strict/rectangles/three.jsonl). Both terminal sides are short bases of trapezoids. The [isolated-rectangle test](strict/rectangles/collar.py) excludes [all 204 raw collars](../../output/z-universal/strict/rectangles/collar.json) with fewer than two short bases. For four 43333 corners it starts at a side of greatest fold and uses at most three parameters.

## Simultaneous contractions and deficits nine through twelve

The [contraction note](../../output/pdf/pass-z-simultaneous-contractions.pdf) gives a minimum cover of the 833 recorded types with rectangles and deficit at least three by 120 starting maps. The [structural audit](strict/reductions/README.md) tests all simultaneous zero sets on each recorded map. Independently, the [deficit twelve replay](strict/growth/README.md) starts from the angle words, exhausts 437 rectangle roots and certifies exactly [159 types](../../output/z-universal/strict/growth/types12.jsonl). The [rigidity theorem and mixed census](../../output/pdf/pass-z-terminal-rigidity.pdf) add five types at deficit eleven and 93 at deficit ten. The [complete d = 9 census](strict/growth/UNIFORM.md) adds 54 types. This brings the independently exhausted strata to **5,680 types**. The later core census also exhausts deficits three through eight with rectangles.

## One rule for pass Z

[Pentagon-preserving contractions](strict/growth/UNIFORM.md) reduce each inverse step to at most six vertices over an old vertex. The [independent run](../../output/z-universal/strict/terminal-growth/uniform/replay.json) expands every boundary input and the seven independently generated sources at d = 9. It constructs all 54 at d = 9 and 228 types in the open strata. A [separate control](../../output/z-universal/strict/terminal-growth/benchmark/fixed/replay.json) supplies 78 more recorded sources and recovers all 576 recorded types in the test range. The [independent source census](strict/growth/sources/README.md) now covers this range.


## Terminal search and inverse steps

The [terminal search](strict/growth/TERMINALS.md) starts at a rectangle or, for d < 12, at a pentagon or a face on a five-acute apex. The [elementary opening theorem](../../output/pdf/pass-z-elementary-openings.pdf) bounds the increase in dimension of the length space and gives an inverse procedure for a restricted class. The seven controls produce [32 distinct children](../../output/z-universal/strict/terminal-growth/openings/fan-types.jsonl) in one step.

## The eight-pentagon threshold

[Conjecture I](forced/README.md) holds without rectangles. At least eight pentagons force the total number of pentagons and five-acute apices to equal twelve. The [proof](../../output/pdf/pass-z-conjecture-i.pdf) includes an exact example with seven pentagons and zero apices. The [collected volume](../../output/pdf/pass-z-pentagon-proofs.pdf) includes the reduction below.

## Geometric reduction for the equality case

The [exclusion of 3356](no_h/README.md) establishes the four-source reduction when the number of pentagons plus the number of five-acute apices is twelve. The [collected papers](../../output/pdf/pass-z-equality-with-proofs.pdf) include the local contraction arguments, the mixed fold lemma and apex rigidity.

## One command for the whole pass

From the project root, with Python 3.10 or later, Z3 Python bindings and a C++17 compiler, run

```sh
python3 research/z_universal/star_census.py --all --workers 32 --work-dir output/pass-z-replay
```

The same program and its C++ source are also bundled in a single portable file. With Python, Z3 and the compiler installed, run `python3 pass-z.pyz --workers 32` from the directory where you want the output. The default output is `pass-z-run` in that directory. Rebuild the file with `python3 research/z_universal/package_whole_pass.py output/z-universal/pass-z.pyz`.

A fresh directory starts from the five angle words. The program derives its own angular tables. The older catalogue, lists of belts and previous realizations are unnecessary. The default run uses up to 24 hours. Repeat the command to resume, add `--status` for a read-only coverage report, or use `--hours 0` for an invocation without a deadline. The ledger saves completed face-count groups and verified bodies. An interrupted group restarts its sewing. Short tests can use `--through 9` or `--sample 64 --job-seconds 90` in a separate directory.

Curvature and Euler give 59,116 groups indexed by vertex count and the counts of pentagons, triangles, rectangles and oblique quadrangles. Within a group both oblique angle words are available whenever their counts permit. Every required face must admit a collar specifying the complete vertex star at each corner. The program sews the possible collars, choosing one exposed edge and trying every compatible partner. The choices determine the actual stars and the parallelogram/trapezoid split. It identifies the resulting angle-labelled spheres up to reflection and verifies strict convex realizability.

The program writes `summary.json` and a SQLite ledger. It emits `catalogue.jsonl` when every group in the requested scope finishes and every closed map has a geometric decision. Earlier exports are named `catalogue.partial.jsonl`. A certificate for the entire pass requires both `scope = full` and `exhausted = true`. The [one-page proof](whole_pass.tex) gives the completeness argument.

## Exhaustion argument

1. **Bound the inventories.** At a vertex with $j$ pentagons, the angular defect in degrees is $12j+30h$ for an integer $h\ge0$. If $j=0$, then $h\ge1$. Summing the defects gives $\sum j=5p$ and $\sum h=24-2p$, so $p\le12$ and $V\le24+3p\le60$. The dynamic program in `face_budgets.py` adds one admissible vertex star at a time. Euler's formula and the totals of right and obtuse corners give the possible counts of each face. Summing oriented unit edge tangents over the whole sphere rules out a single trapezoid, since the tangents cancel on every other face and have nonzero sum on a trapezoid.
2. **Enumerate angle-labelled spheres.** At a fixed vertex and pentagon count, `plantri` enumerates the possible simple three-connected plane maps. Try every allowed cyclic angle word on each quadrilateral and identify maps up to reflection. The second enumerator starts with the complete cyclic vertex stars around each facet. The counts of these neighborhoods must agree at every vertex and on both sides of every edge. Glue all balanced inventories by picking one exposed side and trying every compatible partner. A convex realization supplies one of these choices at every step. Neither route needs an initial collection of solids.
3. **Decide geometry.** Both endpoints of an edge must admit its dihedral. Closed, outward-rounded cells enclose the joint dihedrals at each vertex. Any true realization retains support through every deletion. For surviving maps, an exact-coordinate witness establishes the angles, positive lengths, strictly convex facets and strict supporting planes. The final feasibility problem is polynomial over the real algebraic numbers. Every search cutoff or unresolved metric is recorded as open.

This geometry check suffices for the parquet condition on this alphabet. The triangle, rectangle and pentagon are equiangular already. In either oblique quadrilateral, cut a sufficiently small equilateral triangle from each acute corner. The remaining hexagon has six angles of 120°, giving a partition into equiangular pieces.

Each body belongs to exactly one face inventory. A canonical traversal of the surviving corner-labelled map identifies multiple roots and mirror images. The four standard families contribute no body to this alphabet with a trapezoid. The prism and antiprism have no such facet, and a proper parallel section of an $n$-antiprism has $2n\ge6$ sides.

## Eleven vertices and one pentagon

Run these commands in the project root. The map search uses a C/C++ compiler, Python 3.10 and `z3-solver`. The neighborhood search also uses `ortools`. The environment under `tmp/z-universal/venv` on this Mac has both installed.

```sh
python3.10 research/z_universal/pass_z.py 11 1 --workers 3
tmp/z-universal/venv/bin/python research/z_universal/pass_z.py 11 1 --engine collars --triangles 5 --trapezoids 5 --bins 128 --timeout-ms 20000
python3.10 research/z_universal/pass_z.py --all --plan
```

The first command exhausts every face inventory at eleven vertices and one pentagon. The second independently derives the unique survivor in its inventory. Each produces JSON Lines in `output/z-universal` with the angle map, exact coordinates and an exhaustion summary. Use `--timeout-ms 0` to give the final algebraic decision unlimited time.

The last command produces the finite partition for the whole pass. Its counts include inventories that may fail every global test. A batch search writes one file per vertex and pentagon count and a final index with the total and the exhaustion status. The cost of exhausting the full partition remains unmeasured.

## The 26-vertex benchmark

Starting with eleven equiangular pentagons, five equilateral triangles and five trapezoids, run

```sh
python3 research/z_universal/star_census.py --P 11 --T 5 --Z 5 --workers 4 --output output/z-universal/benchmark-26.json
```

This search needs Python with Z3 and a C++17 compiler. It enumerates the possible multisets of cyclic vertex stars from total corner counts. For every face, it lists the compatible stars at its corners. A proposed multiset survives only if its sectors have supporting faces and each exposed side has a possible partner. Fixing the multiset also fixes the exact number of occurrences of each rooted cyclic sector. During gluing, each new facet spends those sector counts and one face count. For each multiset, choose a required sector, try every possible incident face as the root, and glue the most constrained exposed side to every possible partner. Partners include both an existing exposed side and a side of a new facet. A realized body follows one permitted branch at every step.

The count falls from 15,821 vertex multisets to 1,827. Exhausting these in 801,371 gluing states gives three angle-labelled spheres up to reflection. The two caps on the underlying dodecahedron occupy facets at dual-graph distance one, two or three. The adjacent placement fails an exact convex-link inequality. The other two yield independently verifiable coordinates and 456 strict facet-support inequalities apiece. The result file records every profile that reached gluing, its exhaustion status and all three geometric decisions.
