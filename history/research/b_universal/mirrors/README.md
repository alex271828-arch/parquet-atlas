# The icosahedral mirror calculation in pass B

The [unified seven-word enumeration](../README.md) gives the current upper bound. The historical account below predates it.

[Paper](../../../output/pdf/pass-b-mirrors.pdf) · [AMS-LaTeX](pass-b-mirrors.tex) · [Results](../../../output/b-universal/mirrors)

The independent theorem concerns contributing reduced bases containing B or H on the seven words T, R, P, A, Z, B, H. Their **reduced** normal fan must admit a placement on the indicated circles. The original polyhedron can have extra cuts. Counting is up to reflection.

| Calculation | Reduced maps tried | Contributing bases | Ordinary cores |
|---|---:|---:|---:|
| One icosahedral mirror system, optional check | 133 | 71 | 455 |
| Two systems, including the preceding row | 368 | 269 | 1,870 |
| Other recorded constructions from fifteen five-word maps | 101 | 101 | 617 |

The two-system calculation is exhaustive within its geometric hypothesis. The last row replays edits extracted from the old census. It establishes realized examples and exact recovery. An upper bound off the mirror arrangement is open. No bound on how many possible parents or edits exist is inferred from those fifteen starting types.

## Independent run

From the project root use Python 3.10 with the dependencies of the [angular reduction](../README.md) including python-flint, NetworkX, SciPy and z3-solver. Keep assertions enabled. The geometry and enumeration are local and deterministic. The same C++ compiler and POSIX fork support as in the pass Z proof are needed for the final link certificates. Choose an empty working directory.

```sh
D=research/b_universal/mirrors
W=$(mktemp -d)
python3.10 -B "$D/run.py" two "$W/two" --workers 5
```

This is the entire mirror proof. It takes about one minute on the development Mac. It reads neither the pass B archive nor the pass Z catalogue. It constructs the two systems from the vertices of a regular icosahedron.

* [geometry.py](geometry.py) verifies the sector table in exact real algebraic numbers. The planes are perpendicular to icosahedral edge midpoints, with the second system reflected about the equator perpendicular to a vertex. It checks the ten rows, the 20 transverse arcs, the forbidden mixed angles and the right-angle crossings. The five planes through the axis are common.
* [double.py](double.py) exhausts selections in one lune, plus transitions across a shared meridian. Each selection takes whole transverse arcs. At a point with four, six or ten rays the allowed bit patterns are empty, straight or a permitted complete face. A transition records all eleven meridian intervals. Arcs flanked by 6 sectors at both ends violate I. The only transverse arcs whose two endpoints can both be six-ray nodes are (5,6) and (6,5). They are incompatible with each other. A flag on either arc is passed only when it has no active intermediate cross. Thus zero or one such flag suffices. Deleting states with no predecessors or successors, retaining strongly connected components and starting at a least visited state all preserve every cyclic walk. The last test at both poles and the ten-step length give a finite enumeration. Longitude reversal, rotation and pole interchange preserve the system.
* [sweep.py](sweep.py) retains full cyclic orders, suppresses straight points, rejects reducible maps and canonicalizes complete dart tuples. [positions.py](positions.py) verifies all 368 representative embeddings. Every occupied arc lies in a mirror, every turn is correct, and every cell has strict supporting great circles. The numerical proposal stage of the separate edit experiment plays no role in this verification.
* [census.py](../census.py) inverts the three reductions and tests the resulting cores. [certify_small.py](../certify_small.py) certifies the strict fans and the existence of a positive opening with B. [project.py](project.py) verifies the certificates a second time and reduces each core to its base. The integer in parents.json gives the zero-based index in the sorted list of contributing bases for each entry in the sorted list of certified cores. The directory also stores exact proofs, full maps, masks and stage counts.
* The optional [single.py](single.py) check uses [ico.py](ico.py) and the barycentric subdivision of one icosahedron. Select the fivefold stars first. Opposite rays at the edge midpoints agree. At each triangular face centre consider the three rays coming from fivefold nodes. If none are present, the other three agree. With one, the opposite ray is forced and the two others agree. With two, both opposite rays are forced. All of this follows by listing the allowed six-ray patterns. This produces a small independent subclass, included in the two-system total.

## Other recorded cases and comparison

```sh
python3.10 -B "$D/run.py" other "$W/other" --workers 5
python3.10 -B "$D/run.py" single "$W" --workers 5
python3.10 -B "$D/compare.py" "$W"
```

[recipes.py](recipes.py) starts with the five-word list and [101 stored edits](../../../output/b-universal/mirrors/other/edits.json). Each record identifies its parent, numbers its normals, optionally reverses orientation, and replaces specified directed arc records. Each arc record gives origin, endpoint, preceding sector and next neighbour. The same script checks erasure back to the parent. In five cases the erasure follows insertion of a square centre at a regular spherical 3333 cell. The four side cosines are verified to be 1/3 before insertion. All resulting bases undergo the same full inverse and certification as the two-system run.

[compare.py](compare.py) alone in this sequence reads the earlier B archive. It tests equality of full codes, checks the single-system inclusion and produces the parent ledger. To repeat discovery of the edits in the default output directory, run [the erasure census](../h_coarse/README.md), [the exceptional edits](../h_exchange/README.md) and then `python3.10 -B research/b_universal/mirrors/recipes.py --discover`. Discovery reads archived controls. The parent prefixes select one small cover found from the successful erasures. No minimality claim is needed.

The historical comparison can also be organized without splitting off the entire two-system class. Direct pentagon-preserving erasure reaches the five-word list for 354 of 370 recorded bases, square insertion followed by erasure for five more, and an exactly checked change on the mirror arrangement for eleven more. The latter eleven are all in the independent 269. Of the original 22 H-only bases these counts are 17, 1 and 4 respectively.
