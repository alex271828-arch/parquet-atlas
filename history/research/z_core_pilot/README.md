# Generating pentagon-free cores in pass Z

The input consists of the four face words T, R, A, Z. Each vertex has positive angular defect, a multiple of 30 degrees. A core or opening can therefore have at most 24 vertices. The reported order V always counts vertices of the core. The scripts take account of reflection.

## The enumeration

Choose the first free directed edge. Either sew it to an available edge or attach a face there. A short base of Z may never be joined to another short base of Z. Stop when the spherical map closes. A Z-free core must have an eligible site for an opening. The short Python implementation is [direct_growth.py](direct_growth.py).

For timing at larger orders, [candidates.cpp](candidates.cpp) instead gets embedded maps from plantri and assigns all seven possible markings to each quadrilateral. It counts a marking once under the full automorphism group of the map. The two implementations can be compared directly on proper spherical maps. The production pilot used the more inclusive connectivity-two switch.

The common fold rule is that each edge must admit the same dihedral at both ends. For a trivalent end this value is fixed. For a higher-degree end use the project's algebraic spherical-link interval. At an opening the two new normal triangles combine into the original four-sided normal cell. Consequently its range already includes the opened value. The code checks this inclusion directly for both eligible third angles. The ordinary ranges are a necessary test even for a core that admits no positive metric realization. The test compares the allowed ranges on each edge separately. Different edges may still demand incompatible choices at the same vertex. The interval table is generated from arbitrary cyclic angle words in [polygon_hinges.py](../pp40_blind/six_contacts/polygon_hinges.py). It contains no catalogue data.

Finally enumerate simultaneous openings, decide the expanded body, and retain the parent if any opening realizes a PP. A triangle may be opened at most once. [check_openings.py](check_openings.py) records decisions and witnesses. The independent archival comparison scripts are used after generation.

## Why simple spherical maps suffice

Contracting the paired short bases in the primal map joins pairs of adjacent triangular cells in the spherical normal fan. Their union is strictly convex. Indeed, at either trapezoid normal its new angle is twice 60 degrees. The other two angles stay strictly below 180 degrees. All four normals lie in the hemisphere centered on the sum of the two trapezoid normals. To see this for an end-face normal, the common spoke dihedral has cosine
\((\cos 120^\circ)(1-\cos k)/(\sin120^\circ\sin k)<0\), where \(k\) is the third face angle. Thus that normal has positive dot product with both trapezoid normals. Central projection to a plane now gives the usual convex-quadrilateral argument. All contractions join disjoint pairs of triangles. The resulting subdivision has strictly convex cells with proper intersections, since intersections of spherical convex cells in their hemispheres follow the unique short arc, and no cell side has an intermediate straight-angle vertex. Its dual is a polyhedral map. This argument concerns normals only. Supporting plane offsets and positive edge lengths must be tested on the opened body.

## Commands

From the project root, build once and run a count at a chosen order.

```sh
sh research/z_core_pilot/build.sh
Z_CORE_RANGES=1 tmp/z-core-pilot/generate -pc2m3f4u 12
```

The default output is a few counters. Set `Z_CORE_EMIT=1` as well to stream the surviving candidates. The compiled pilot is for the pentagon-free sector. To repeat the small independent gluing control with the same edge ranges, run

```sh
python3 research/z_core_pilot/direct_growth.py --vertices 8 --sector Z-bearing --edge-ranges
python3 research/z_core_pilot/direct_growth.py --vertices 8 --sector Z-free --edge-ranges
```

To decide openings through eight core vertices, use the project Python environment with FLINT and Z3.

```sh
Z_CORE_RANGES=1 python3.10 research/z_core_pilot/check_openings.py 8 --workers 4 --output /tmp/z-openings-through-8.json
```

[The candidate census](../../output/z-core-pilot/candidate-census.tsv) lists every tested order, its timings, and exact control matches. [The opening decisions through order eight](../../output/z-core-pilot/openings-ranges-through-v8.json) and [at order nine](../../output/z-core-pilot/openings-ranges-v9.json) include all the resulting bodies. [The bounded decisions at order ten](../../output/z-core-pilot/openings-ranges-v10.json) retain every undecided opening explicitly. [The comparison](../../output/z-core-pilot/verified-openings-comparison.json) checks canonical parent and child codes together. Earlier runs with fewer tests or shorter solver timeouts are intermediate benchmarks. The timing is local. Exact realization and archival comparison times are separate from candidate generation.

## Eight pentagons covering forty vertices

For the sector of eight disjoint pentagons with quadrilateral exterior, run

```sh
python3.10 -S research/z_core_pilot/eight_local_proof.py
```

The checker regenerates the angular collars from the face words, matches neighboring collars and adds the surviving vertex defects. The sole remaining pentagon collar would give a total defect of 1,440 degrees. The run includes a pentagonal frustum, octahedron and icosahedron as positive controls. [Proof](../../output/z-core-pilot/eight-pentagon-verdict.pdf) · [Recorded run](../../output/z-core-pilot/eight-pentagon-verdict.json)

Allowing exterior triangles gives two whole-sphere inventories. One has 32 triangles, six rectangles and four trapezoids. The other has 36 triangles, six rectangles and two trapezoids. Both force incompatible orientations of the triangle on a trapezoid's long base.

The following replay starts from the face words and uses Python 3.10+ with OR-Tools 9.15.6755. It fails explicitly if its inventory search times out. [One-page proof](../../output/z-core-pilot/eight-tri-verdict.pdf) · [Complete inventories and endpoint witnesses](../../output/z-core-pilot/eight-tri-verdict.json)

```sh
python research/z_core_pilot/eight_tri_certificate.py
```
