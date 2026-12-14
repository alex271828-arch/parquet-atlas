# Excluding the cyclic star 3356 in the equality case of pass Z

[Proof](../../../output/pdf/pass-z-no-h.pdf) · [Proof with all three companion papers](../../../output/pdf/pass-z-equality-with-proofs.pdf) · [AMS-LaTeX](main.tex) · [Verification log](../../../output/z-universal/no_h/verification.txt)

Assume maximal facets T, R, P, A, Z with a trapezoid present and p + u = 12. Under these hypotheses 3356 is impossible in both cyclic orientations. This supplies the remaining hypothesis of the [apex rigidity result](../apex/README.md) in the rectangle-free case. The independent belt argument covers rectangles. The conclusion is the necessary four-source reduction of [Conjecture II](../pentagons/apex_conjecture.tex). The [eight-pentagon theorem](../forced/README.md) proves the equality for eight or more pentagons without rectangles.

## Proof guide

- [Link data](links.tex) and [parallelograms](locations.tex) use the [mixed fold proof](../mixed_fold/README.md).
- [Adjacent tips](tips.tex) and [paired apex links](paired.tex) exclude the new placements at a trapezoid. The final two-angle check is repeated via [three diagonal identities](identities.tex).
- [Short bases](bound.tex) and [ordinary long-base ends](ordinary.tex) specify how to use the [old local exclusions](../contraction/README.md) without any limit on the number of apices.
- [Rectangles, consequence and reproduction](end.tex) finish the argument.

## Reproduction

Run from the project root with Python 3.10, python-flint, SymPy, a C++17 compiler and Tectonic.

```sh
python3.10 research/z_universal/no_h/verify.py
mkdir -p tmp/z-universal/no_h
tectonic --outdir tmp/z-universal/no_h research/z_universal/no_h/main.tex
cp tmp/z-universal/no_h/main.pdf output/pdf/pass-z-no-h.pdf
```

The driver checks angular bounds and calls the earlier verifiers. No saved pass Z data enter the proof. The Johnson inspection uses the project's copies of the Johnson face cycles. The geometric reductions are in the papers.

To combine the four papers, run [assemble.py](assemble.py) with Python and pypdf after rebuilding their individual PDFs. The bookmarks follow the order of the bibliography. The page labels H, C, M and A preserve each paper’s printed page numbers.
