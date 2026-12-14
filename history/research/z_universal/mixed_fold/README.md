# Mixed fold lemma in pass Z

[Fourteen-page proof](../../../output/pdf/pass-z-mixed-fold-lemma.pdf) · [AMS-LaTeX](main.tex) · [Verification log](../../../output/z-universal/mixed_fold/verification.txt)

On the rectangle-free alphabet T, P, A, Z, assume p + u = 12. Every exterior fold between a pentagon and a face presenting an acute corner is at least y = 15.752734213506… degrees. The star H = 3356 and its reflection are allowed. The argument does not assume regular apex links or any initial edge lengths.

The note uses earlier local estimates in [the contraction proof](../../../output/pdf/pass-z-contraction-theorem.pdf) and [the apex calculations](../../../output/pdf/pass-z-apex-rigidity.pdf). The first PDF supplies, in particular, the pentagon and trapezoid tests on pages 12–23 and the two triangular cases on pages 26–30. The conclusion of apex rigidity is not an input.

## Reproduce the checks

From the project root, with Python 3.10, python-flint, SymPy and a C++17 compiler, run

```sh
python3.10 research/z_universal/mixed_fold/verify.py
```

The driver includes the earlier contraction verifier and several checks of independent interest. Its input is the angle alphabet and the ranges explained in the proofs. There are no saved polyhedra or numerical realizations as inputs. The finite checks certify local inequalities. The geometric reductions and case distinctions are in the text.

To rebuild the paper with Tectonic from the project root, run

```sh
mkdir -p tmp/z-universal/mixed_fold
tectonic --outdir tmp/z-universal/mixed_fold research/z_universal/mixed_fold/main.tex
cp tmp/z-universal/mixed_fold/main.pdf output/pdf/pass-z-mixed-fold-lemma.pdf
```

## Proof map

| Argument | Source | Arithmetic |
|---|---|---|
| Reduction to a triangle at an apex | [nonapex.tex](nonapex.tex) | [Earlier estimates](../contraction/further/verify.py) |
| Bound on the two equal leg folds | [z_large_leg.tex](z_large_leg.tex) | [Endpoint checks](z_large_leg_check.py) |
| No second apex across the middle crease | [middle_all.tex](middle_all.tex) | [Three variables](middle_all_check.py) |
| H at a least fold | [mixed_h.tex](mixed_h.tex) | [One variable](mixed_h.py) |
| C at a least fold | [Two C corners](first_c.tex), [C,B](cb.tex), [two parallelograms](cc.tex), [C,G](ordinary_c.tex) | [Angle transfers](../apex/a_check.py), [symmetry](cc_check.py) |
| Opposite apex | [T,T](opposite.tex), [C,G extension](opposite_ch.tex), [Z,T](zt.tex), [Z,Z](zz.tex) | [T,T](opposite_check.py), [Z,T](zt_check.py), [Z,Z](zz_check.py) |
| Ordinary opposite end | [pn_extension.tex](pn_extension.tex) | [PNPNN and PNPAN](../contraction/further/GG_check.py), [PNPPN](../contraction/further/pn_check.py) |

The [subsequent exclusion proof](../no_h/README.md) uses this lemma to eliminate H throughout the equality case.
