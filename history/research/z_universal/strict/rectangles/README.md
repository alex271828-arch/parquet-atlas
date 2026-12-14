# The first two deficits with rectangles

The [paper](../../../../output/pdf/pass-z-rectangle-strips.pdf) treats convex maximal faces on the alphabet T, A, Z, R, P with at least one trapezoid and one rectangle. The deficit is d = 12 − p − u, where p counts pentagons and u counts vertices with five acute sectors.

The case d = 1 is impossible. At d = 2 with rectangles, there are exactly **103 types up to reflection**. In each, the rectangles form a single open strip with both terminal sides on short bases of trapezoids. There are 100 types with one rectangle and three with three rectangles.

## Reproduction

From the project root use Python 3.10 with the project dependencies, including python-flint, and C and C++20 compilers. The interval check uses the 128-bit integer extension provided by Clang and GCC.

```sh
python3.10 research/z_universal/strict/rectangles/run.py
```

Use `--output DIR` for a different output directory and `--workers 4` to select parallelism in the inverse enumeration. The other checks run locally in sequence. The optional command below compares the resulting maps with the old catalogue, including both orientations.

```sh
python3.10 research/z_universal/strict/rectangles/audit_strips.py output/z-universal/strict/rectangles
```

The single command with `--compare` does both in order. The exploratory `diagnostic.py` reads the old catalogue and is outside the proof and replay. To compile the paper, use `tectonic research/z_universal/strict/rectangles/main.tex`. The published copy is `output/pdf/pass-z-rectangle-strips.pdf`.

## Proof and generated records

* The component argument uses [the earlier belt test](../../contraction/rectangles.cpp). The local flank obstruction eliminates three collars. [screen.py](screen.py) and [screen.cpp](screen.cpp) exclude the remaining 62 roots with a triple contact or higher cost. The program reuses the face collar and vertex growth code with only two budgets. All 26,401 states finish with zero closed maps and no interrupted roots. The [root log](../../../../output/z-universal/strict/rectangles/screen.json) gives separate counts.
* [contacts.cpp](contacts.cpp) checks the table for point contacts. [contacts_strip.py](contacts_strip.py) and [ends.py](ends.py) check the transfer inequalities that force length three and restrict the terminal faces. [trivalent_check.py](trivalent_check.py) and [short.py](short.py) support the isolated rectangle lemmas.
* The two five-valent corners at an unmarked end would border a long base or a triangle. [unmarked_z.py](unmarked_z.py) certifies the long-base comparisons. [unmarked_tri.py](unmarked_tri.py) excludes a five-acute apex on the triangle. [ordinary_tip.py](ordinary_tip.py) certifies the ordinary-tip argument, including the strict convexity of all numerical reference links. The auxiliary calculation [marked.tex](marked.tex) and [marked.py](marked.py) treats one end of each kind independently. The main proof covers both possibilities for the opposite end and does not require this auxiliary calculation.
* [inverse.py](inverse.py) traces paths from the four augmented sources in [openings](../../openings/README.md). It tests strict positive lengths after all openings. The [summary](../../../../output/z-universal/strict/rectangles/summary.json) and [103 angle-labelled maps](../../../../output/z-universal/strict/rectangles/types.jsonl) are independent of the [optional audit](../../../../output/z-universal/strict/rectangles/audit.json). The driver also saves [the three dodecahedral maps](../../../../output/z-universal/strict/rectangles/three.jsonl). Each face is represented by a vertex cycle and the corresponding cyclic list of angle labels.

## The isolated rectangle with at most one short base

The last five pages of the paper give one proof for both mark counts. To run the collar proof from the project root, use

```sh
python3.10 research/z_universal/strict/rectangles/collar.py
```

[collar.py](collar.py) enumerates the four-tuples of eight corner stars, matches pentagon incidences, counts marks and takes orbits under rotations and reflection. [collar.cpp](collar.cpp) tests the resulting words without saved masks or maps. The [replay log](../../../../output/z-universal/strict/rectangles/collar.json) records all 204 exclusions, with 236,355 terminal boxes.

* At each vertex intersect bounds from the spherical link with the bounds on the incident edges. Keep exact comparisons with four reference links and their subdivisions by Cauchy's sign lemma.
* Across an edge try each allowed triangle or quadrangle and require a continuation across every other side. Independent branches give a necessary condition. When two branches reach the same known vertex, we can also match their predictions there.
* Subdivide the fold ranges until a contradiction is reached. On the first 203 collars, begin with the four rectangle folds and branch on the remaining comparison cells at the bisection limit. The positive control has two opposite short bases.

### Four corners of type 43333

The final collar starts at a side of greatest exterior fold. The opposite face is a triangle or a trapezoid. Enumerating the star at the other end of a leg gives six cases. That star requires at most two parameters. Adding the chosen rectangle fold determines the link at the near corner. The same local test applies. For a triangle with five acute sectors at its tip, walking two faces each way around the tip reaches the same edge. Compare both predictions for its far endpoint. The only extra incidence check uses the angle sum of a Euclidean triangle.

The six cases fail in 158,865 terminal boxes. The longest path takes 40 bisections. In the log the last collar sums six trees, and each individual tree has twice as many nodes as leaves minus one. An unresolved box or a budget interruption is reported separately and fails the replay.

The earlier [46 filtered collars](../../../../output/z-universal/strict/rectangles/single.json) and the separate twelve-triangle argument are outside the proof. To repeat the historical one-mark comparison, run `python3.10 one_mark_replay.py` here.
