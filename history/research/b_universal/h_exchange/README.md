# Sphere edits on the residual B/H controls

Run from the project root after [the erasure census](../h_coarse/erase.py).

```sh
python3.10 -B research/b_universal/h_exchange/exchange.py
python3.10 -B research/b_universal/h_exchange/exchange.py --verify
```

The first command searches for replacements and runs exact verification. The second replays the stored [witnesses](../../../output/b-universal/h-exchange/witnesses.json.gz). Use the project Python 3.10 environment with assertions enabled.

The input is the 16 archived small B/H angular bases for which erasure alone gave no positive five-word parent retaining all pentagons. Five admit a square insertion at a spherical 3333 cell followed by erasure. For the other eleven the program tries changes on the icosahedral mirror circles. In three cases it uses one arrangement, in eight cases two differently oriented arrangements on separate regions. A Boolean variable on each editable subarc says whether to keep it. Locally one must see no rays, two opposite rays, or the sectors of an allowed face. The objective minimizes the number of changed subarcs. The two-domain trials take only the first minimizing solution on each domain.

These searches produce eleven distinct positive five-word maps. All eleven also occur among the 253 targets of direct pentagon-preserving erasure on other controls. Three of the sixteen edits decrease the number of pentagons by one. The construction is a test on known bases. It does not prove that an arbitrary B/H angular base admits any of the edits.

## Verification

The geometric proposals use floating point. The verifier needs only the integer maps and edits. Each row `[i,j,k,h]` gives a directed spherical arc from normal i to normal j, the sector label k immediately before that arc at i, and the next neighbour h. Source normal indices are the zero-based face indices of the canonical input. Fresh normals use larger indices. Unused indices may occur. The records include full source and target maps, both lists of changed rows, and the undirected arcs removed and added.

The verifier checks both directions of every edit, compares each target in full with the pass-Z and no-Z lists, and checks positive lengths on the target. To check the common directions it propagates the exact trivalent and quadrivalent folds over the source. A spanning set of known folds is enough. Starting from one normal and one tangent it develops the sphere using rotations by the given sector angles and the exact fold cosines.

Each retained normal stays fixed. Given one known neighbour at a retained normal, every tangent at it in the target is prescribed by the target sectors. Two independent great circles so obtained determine a new normal up to sign, which the tangent fixes. All these calculations use FLINT real algebraic numbers.

Finally, the verifier checks both complete spherical maps. Every normal is unit, every directed tangent undergoes the specified oriented turn to the next tangent, and the turns sum to one revolution. On each cell every oriented edge has every other vertex strictly on its right. Indeed these supporting great circles give a strict convex spherical cell. The sum of the inward unit normals of their supporting planes has positive dot product with every vertex, so one may check convexity by central projection into a plane. The cells fit locally across edges and around vertices. Thus the sphere map is a local homeomorphism from a compact connected sphere to the sphere, hence a homeomorphism. The verification establishes a shared-normal realization of each pair, without assuming that the original base itself has positive lengths.
