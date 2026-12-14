# Pass Z contraction with eleven and twelve pentagons

[Contraction theorem and proof](../../../output/pdf/pass-z-contraction-theorem.pdf) · [AMS-LaTeX source](further/theorem.tex) · [Verification log](../../../output/z-universal/contraction/further/verification.txt)

The theorem now covers all convex polytopes on the pass Z alphabet with eleven or twelve pentagons and at least one trapezoid. In the absence of rectangles, the cyclic star 3356 is impossible in either orientation. The proof permits 53333 and arbitrary initial side lengths. The first two pages give the proof outline. The program checks local implications in that argument. It reads no reference polyhedra, parent catalogue or saved search results.

To verify the complete argument from the project root, use Python 3.10 with python-flint and SymPy and a C++17 compiler.

```sh
cd research/z_universal/contraction
python3.10 further/verify.py
```

The [combined verifier](further/verify.py) runs the interval tests and compiles the rectangular check in a temporary directory. The [PDF builder](further/assemble.py) uses pypdf and Tectonic. Run it as `python3 further/assemble.py`.

**Correction to the apex check.** In `further/apex_check.py`, the check at the far acute corner of a parallelogram in `testC` now uses D(t), with t the outgoing pentagon fold after transfer at C. It previously used D(m), with m the incoming fold. The full verifier was rerun and the 9.95 bound still holds. The [apex rigidity proof](../apex/README.md) gives the formulas and a separate interval test of this bound.

| Step | Source | Arithmetic |
| --- | --- | --- |
| Ordinary parallelograms and small pentagon folds | [A](further/A.tex), [lower bound](further/m.tex), [propagation](further/m_cases.tex) | [A](further/A_check.py), [m](further/m_check.py), [propagation](further/special_check.py) |
| Exceptional vertex | [366, 3336, 5333](further/E3.tex), [33333](further/UZ.tex) | [three exclusions](further/E3_check.py), [no trapezoid](further/UZ_check.py) |
| Triangle with apex 33333 | [propagation](further/apex.tex), [parallelogram](further/cah.tex) | [apex](further/apex_check.py), [derivative signs](further/cah_check.py) |
| Five triangles | [PNPNN](further/GG.tex), [PNPPN](further/pn.tex) | [two variables](further/GG_check.py), [one variable](further/pn_check.py) |
| Short bases | [parallelograms at 33333](further/A11.tex), [acute sectors](further/short.tex) | [A](further/A_check.py), [short bases](further/short_check.py) |
| Two 3356 endpoints | [short base on a pentagon](further/HHfull.tex), [both bases on pentagons](further/bases.tex) | [first case](further/hh_check.py), [second case](further/bases_check.py) |

As a separate regression test, `python3.10 further/compare.py` directly checks edge agreement, opposite sides on each rectangle, and the matching on each saved map. [All 2,535 passed](../../../output/z-universal/contraction/further/controls.txt). This check cannot establish completeness. An independent enumeration of parents and their inverse operations remains a separate task.

## Earlier partial proof

The [earlier note](../../../output/pdf/pass-z-contraction-proof.pdf) contains an alternative finite calculation for maps without 53333. Its open case is resolved in the new proof above. The commands below reproduce that earlier calculation.

The finite proof is local. It reads no polyhedra, previous dihedral tables or saved search results. Run the following from the repository root. The Python checks used Python 3.10, python-flint 0.9.0 and SymPy 1.13.1 with assertions enabled. The C++ calculation uses standard C++17 and a compiler supporting `__builtin_ctzll`.

```sh
cd research/z_universal/contraction
python3.10 verify.py > /tmp/pass-z-verify.json
python3.10 angle_check.py
python3.10 local_check.py
python3.10 exceptional_check.py
python3.10 extension_check.py
c++ -std=c++17 -O3 rectangles.cpp -o /tmp/pass-z-rectangle-check
/tmp/pass-z-rectangle-check 256
```

* [pentagon.py](pentagon.py) gives certified bounds for a spherical link, propagates them around a pentagon and generates every angular pentagon ring without a 53333 corner. Both orientations are retained modulo rotations.
* [exception.py](exception.py) encloses the exceptional vertex off the pentagons if present. The parity lemma in [pp60-all.tex](pp60-all.tex) excludes the other possible star 553 independently.
* [join.py](join.py) retains oriented sides supported by both faces and by complete cyclic rows. [cycles.py](cycles.py) implements the final agreement check, including all compatible reverse labels. [verify.py](verify.py) runs the cases on the stated angle alphabet. A surviving row is only a necessary possibility.
* [rectangles.cpp](rectangles.cpp) checks the rectangular link inequalities on a dyadic mesh. The propagation, parity and cap arguments are in [rectangles.tex](rectangles.tex). The program should report 914 initial rows, 346 passing the cycle test, 18 ordinary rows, 264 exceptional rows after parity and 104 after fixing folds.
* The four Python arithmetic checks verify inequalities used in the geometric arguments. The proofs using them are in [F.tex](F.tex), [local.tex](local.tex), [covered.tex](covered.tex), [exceptional.tex](exceptional.tex) and [extension.tex](extension.tex). The [opening note](main.tex) gives the matching proof and the details of the finite calculation.

The [saved calculation](../../../output/z-universal/contraction/verified.json) uses resolution 8192. Running `python3.10 verify.py 16384` produced [identical final angular lists](../../../output/z-universal/contraction/finer.json) for all six cases. Each `stages` record gives the number of pentagon rows before the step, the number of valid rotated vertex labels, and the number of oriented sides after support pruning. The formal agreement test uses the intervals before the angular lists are printed. The [rectangle output](../../../output/z-universal/contraction/rectangles.txt) lists the surviving profiles.

## Optional check against the catalogue

In the earlier proof, only [controls.py](controls.py) reads the project catalogue. Run `python3.10 controls.py` from this directory after the independent checks. It classifies stored examples by the first applicable result and compares all angular face rows in the second group against the finite computation.

| Applicable result in order | 11 pentagons | 12 pentagons |
| --- | ---: | ---: |
| Has rectangles | 30 | 84 |
| No rectangles and no 53333 | 2,010 | 408 |
| Remaining examples with no 3356 | 1 | 2 |
| Outside these results | 0 | 0 |

This [comparison](../../../output/z-universal/contraction/controls.txt) measures coverage of the recorded examples only. The [earlier nine-parent computation](../pentagons/README.md) also uses the recorded catalogue.

## Building the note

Run `python3 assemble.py` with pypdf installed and Tectonic on the path. The individual AMS-LaTeX files also compile separately. The combined PDF has continuous page numbering and bookmarks.
