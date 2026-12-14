# Apex rigidity in pass Z

[Proof and four-source corollary](../../../output/pdf/pass-z-apex-rigidity.pdf) · [AMS-LaTeX](main.tex) · [Verification log](../../../output/z-universal/apex/verification.txt)

The hypotheses are maximal facets T, P, A and Z, at least one Z, p + u = 12 and no cyclic 3356 in either orientation. Edge lengths are free. The proof uses the local estimates on pages 5–14, 19 and 22 of the [companion proof](../../../output/pdf/pass-z-contraction-theorem.pdf). It does not use a list of pass Z polyhedra.

- [Parallelograms](part_a.tex) and [trapezoids](part_z.tex) force regular links at all apices incident to quadrilaterals.
- [Global argument](global.tex) separates the regular and irregular apices, cuts the former and uses Johnson–Zalgaller to exclude the latter.
- [Parallelogram bounds](a_check.py) and [trapezoid bounds](z_check.py) use the companion proof's [cosine-law transfers](../contraction/further/apex_check.py) and [five-ray formula](../contraction/further/m_check.py).
- [Johnson check](classification.py) reads only the face cycles of all 92 Johnson solids from the project's local copies of [McCooey's pages](https://www.dmccooey.com/polyhedra/java/Johnson.html). The inspection can also be done by hand.

From the project root use Python 3.10 with python-flint and Tectonic.

```sh
python3.10 research/z_universal/apex/verify.py
mkdir -p tmp/z-universal/apex
tectonic --outdir tmp/z-universal/apex research/z_universal/apex/main.tex
cp tmp/z-universal/apex/main.pdf output/pdf/pass-z-apex-rigidity.pdf
```

The script verifies interval inequalities and the face-cycle table. The geometric arguments are in the paper. To rerun the earlier local verification, use `python3.10 research/z_universal/contraction/further/verify.py`. The correction to the earlier D(t) input is recorded in the [companion notes](../contraction/README.md).
