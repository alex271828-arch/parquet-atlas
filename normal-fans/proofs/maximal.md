# Maximal parquet fans

The two searches in §§3–4 use the shared library in `lib/`. The order allows reflections. The four infinite series are removed before taking maximal elements.

## Running the searches

From this directory, print all 60 ordinary words with standard Python.

```sh
python3 maximal.py --words
```

For computation use Python 3.10 or later on macOS or Linux, with a C++20
compiler supporting 128-bit integers (Clang or GCC). Set `CXX` if necessary.
Keep Python assertions enabled. The versions used to check this package
were Python 3.10.2, python-flint 0.9.0, NumPy 2.2.4, SciPy 1.14.1,
SymPy 1.13.1 and mpmath 1.3.0.

```sh
python3 -m pip install -r requirements.txt
python3 -B maximal.py run -j 6
```

This one command after installation includes the exceptional mixed search.
Use an empty or new directory for a fresh proof. Repeating the command in
the same directory resumes a run. To run only the exceptional mixed search,
which needs only python-flint, use

```sh
python3 -B mixed.py mixed.json
```

Neither command reads the earlier PP classification, an atlas, the 29 rules,
a list of maximal fans, or a file of surviving words. The only numerical input
file the search reads on a fresh run is `lib/models/witnesses.json`. It supplies proposed
positive integer edge lengths for seven explicit constructions. The code
checks every length, closure equation and specified exceptional side length.
Section 3.1 constructs the four fans covering the relevant coarsenings of the infinite series.

## What enters the proof

* **Facet words.** We use the necessity part of Pryakhin's planar theorem
  (Lemma 1.1 of the paper). A word is constant or one of nineteen mixed words.
  The actual list is at the start of `lib/spherical.py`.
* **Four infinite series.** Every fan outside the infinite series that lies below a
  member of one of them is covered by the two prisms and two strips of §3.1.
  The proof uses the common directions of the edges, the strip closure
  equations and parquet dissections of the four models.
* **Exceptional mixed facets.** The collar tests use strict spherical link geometry,
  disk filling, the small parallel cut and the straight-path test. The code
  checks the local cutoff for labels above 60. It retains a possible larger
  label outside the collar until excluded. The cutoff and the number of
  ordinary chamber words are separate facts. No conclusion of PP §8 is
  assumed. The two elementary gap formulas used in the proof of PP §9
  follow from scalar products and the spherical cosine law.
* **Large constant facets.** We use PP, Theorem 9.1 only outside the infinite series,
  after exceptional mixed facets have been dealt with. Besides ordinary
  orders, it allows 12, 16 and 20 and describes the seam of a one-cut
  antiprism. The additional cap completion argument in §3.3 is needed
  to obtain the four upper fans. The construction checks alone do not
  prove this coverage.
* **Ordinary local geometry.** The maximality tests use the short-wall cut at constant
  nodes, bisection of reflected triangles, the five-sector split, the
  equal-arc belt at twelve pentagonal nodes, polar separation, and the
  sign comparison for strict and weak links. A pole of order five and a
  pentagonal chamber are different objects. The separation calculation
  tests all 261 readings.
* **Realization and comparison.** Use spherical development, integration of
  positive tangent equilibrium and the greatest feasible support for
  optional diagonals. Strict links are unique. A compatible straight-path
  embedding into a certified finer fan excludes a realizable source.
  The unit-face obstructions use Alexandrov uniqueness of convex realization
  for a fixed intrinsic metric, verified alternative hulls or a forced
  reflection. Interval existence uses Brouwer's fixed point theorem.

Lemma 3.2 states the large-facet result with a reference to its proof. The proofs of the geometric tests used in the programs are given in [Collars and caps](lib/collars.md) and [The sixty-word search](lib/geometry.md). The programs perform the finite case checks.
Neither finite ascent nor a global bound on all labels is an additional
premise. Each parallel cut replaces one or more quadrilateral chambers by
triangles. The eleven constructions of §3 and the ordinary area bound give at most 120
chambers for every fan outside the infinite series. Strict refinement increases this integer.

## What the scripts check

`mixed.py` marks the earliest applicable group of exceptional words and
computes collars by matching the shared fold intervals and their outer
neighbors. It stops with an error on an unresolved flexible case. Of 41,462
cycles, 40 rigid collars remain. Five admit a parallel cut. Filling the
others gives 151 closures and 129 distinct maps. There are 126 strict
placements. The three remaining maps are matched to positive constructions
only after the comparison. `mixed.json` records the collars, cuts, closures,
maps and placements. The main calculation checks global maximality.

`maximal.py` generates the polar menu, checks coverage in priority order,
runs disk growth, certifies the closed maps and compares the survivors.
The ordinary menu has 34 triples, 23 quadruples and 3 quintuples, with
141, 109 and 11 readings respectively. A colon in the internal encoding
stands for the single letter 10.

The first 558 branch precedes the area bound on the number of fivefold
nodes. Each subsequent root can use its own word and all later words.
The 439 early roots include the conditional 3445 branch and the two high
label roots preceding 566. Their 80 distinct maps enter the final pool.
There are also two branches without pentagonal chambers and 26 branches
with them. The latter are indexed by 0 through 12 fivefold nodes and
by the presence of a triangle. Worker variants change the choice of root,
the handling of optional bases or the timing of an equilibrium test.
The disk recursion either attaches a chamber or pairs two exposed sides.

The shared library contains the spherical and algebraic routines, explicit
constructions, disk searches, C++ workers and certificate checkers.
`lib/ordinary/frontier.py` compares all branches together. Numerical
proposals require exact or interval verification. An undecided map must
have a certified placement or the program stops.

## Output and replay

The reported run gave 26,208 distinct candidates after screening.

| Decision | Count |
|---|---:|
| Propagation contradiction | 11,853 |
| Weak metric | 9,214 |
| Unit-face obstruction, including merges and reflection | 30 |
| Member of one of the four infinite series | 7 |
| Placement in a strictly finer surviving fan | 4,963 |
| Maximal fan outside the infinite series | 141 |

`run/final/fans.json` gives the survivors as arrays of triples
`[sector label, next dart around node, opposite dart]`. The chamber
successor is next after opposite. `decisions.json` gives one disposition
per candidate, `certificates.json` the additional metric certificates and
`branches.csv` the branch counts. The individual job folders contain
the prefix ledgers, balance and interval records, and metric proofs
obtained during screening. The final independent comparison tried
18,048 oriented pairs.

Repeating the command on a completed run checks completed growth ledgers, recomputes the interval
screens, checks certificates and repeats the final decisions. This
trusts the recorded traversal of completed prefixes. Use a fresh directory
to repeat the entire traversal.

## Optional distributed growth

Run `python3 -B maximal.py run --prepare` to create an early job and
26 portable folders under `run/jobs/`. Copy each of the 26 numbered
folders to one worker machine. From inside it run

```sh
python3 -B search.py -j 30 --chunk 6200
```

The remote jobs need only standard Python and the compiler.
Return `prefix.sqlite`, `distinct.gz` and `progress.json` to the matching
folder, then return `done.json` last. Run
`python3 -B maximal.py run -j 6 --collect` on the coordinator. It
regenerates and checks the worker inputs, runs the early job and both
branches without pentagons locally and processes the numbered jobs as
they arrive. The complete run used two machines with 30 growth workers
each and a local coordinator.
