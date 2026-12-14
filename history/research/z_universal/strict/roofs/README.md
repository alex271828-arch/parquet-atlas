# The thirteen exceptions in rectangle-free pass Z

[Proof](../../../../output/pdf/pass-z-roofs.pdf) · [AMS-LaTeX](main.tex) · [Realizations and first two classes](../../../../output/pdf/pass-z-strict.pdf) · [Preceding local estimates](../../../../output/pdf/pass-z-conjecture-i.pdf) · [Thirteen exceptions](../../../../output/z-universal/strict/thirteen.jsonl) · [Local checks](../../../../output/z-universal/strict/exception-checks.txt) · [Fifty maps](../../../../output/z-universal/strict/types.jsonl)

Consider a body on the face words 333, 3636, 3366 and 55555 with a trapezoid, a pentagon and a vertex off the pentagons whose star differs from 33333. The proof gives exactly thirteen types. Lengths may vary. Both orientations of the angle-labelled map count as one.

| Free vertices other than apices | Construction | Count |
|---|---|---:|
| One 3333 | Square roof | 3 |
| Two 366 | Ridged roof | 7 |
| Three 366 | Triangular frustum on J63 | 1 |
| Five 3333 | Pentagonal frustum joined to a pyramid or to a second frustum | 2 |

The file of thirteen maps retains the one-based line numbers of the fifty-map census. Lines 18–20 come from the two meeting cuts, 25–27 from the single partial cut, 28 from J62 and 29–31 from J63. Line 32 is the triangular frustum. Lines 39–40 are the pentagonal joins.

## Proof guide

1. Pages 1–6. A mixed edge has just one incident pentagon. At a mixed fold of at most 3.546915… degrees a [local roof](local.tex) is forced. The [upper-corner proof](upper.tex) rules out two 3336 by a single-variable calculation. The precise threshold comes from a 5633 link.
2. Pages 7–10. [Both pentagons](outer.tex) admit a simultaneous replacement on the sphere of normals. After restoring two or three pentagonal caps, [at most two cells](fill.tex) of a regular spherical dodecahedron remain to be filled. The [metric argument](metrics.tex) works even when a provisional ridge length would be nonpositive. There are four bases with 1, 3, 3 and 3 roofs respectively.
3. Pages 11–13. A [shared pentagon edge](ue.tex) joining 553 to 5533 forces the triangular frustum. In the absence of the first two configurations, the [high-fold argument](reduction.tex) and [restored cap](six.tex) force every corner on a pentagon to be ordinary.
4. Pages 14–15. [Merge two 366 cells](pair.tex) meeting at their large fold. The merged cell is a 3333 with four folds equal to arccos(1/3). Incidence and curvature exclude the remaining free trivalent vertices.
5. Pages 16–20. [Exclude 3336](free6.tex) by examining its obtuse sector and, for a trapezoid, the opposite side of the short base.
6. Pages 21–24. [Force a pentagonal join](four.tex) from a free 3333. Neither join has the link produced by merging, so no reverse expansion is possible.

Only the local inequalities and incidence arguments of the eight-pentagon paper identified in the proof are used. The new argument makes no lower bound assumption on the number of pentagons. The free nonapex assumption implies the strict inequality by the defect identity.

## Reproduction

The following checks use Python 3.10 and python-flint. Run from the project root with assertions enabled.

```sh
cd research/z_universal/strict
python3.10 check_high.py
for f in roofs/*_check.py; do python3.10 "$f" || exit 1; done
```

[Local links](local_check.py), [shared edge](ue_check.py) and [four acute sectors](four_check.py) check explicit comparisons. [Two upper 3336](upper_check.py) gives 1,392 plus 57 terminal intervals. [An ordinary exterior](free6_check.py) gives 41 rectangles and 9, 34 and 820 intervals. Each branch requires a strict interval decision. The scripts verify numerical steps of the mathematical proof. The deductions about incidence and curvature are written arguments.

The [generator](../run.py) runs these checks and produces the three classes of sizes 10, 27 and 13. See [the main guide](../README.md) for dependencies and commands. The old catalogue is read only by the optional comparison.

Rebuild this paper from the project root with Tectonic.

```sh
mkdir -p tmp/z-universal/strict/roofs
tectonic --outdir tmp/z-universal/strict/roofs research/z_universal/strict/roofs/main.tex
cp tmp/z-universal/strict/roofs/main.pdf output/pdf/pass-z-roofs.pdf
```
