# Shared quadrilateral and dihedral factors

Each closed vertex carries a finite set of cyclic corner-angle words. In a surviving realization its true word occurs in this set. The angular and spherical-link tables give outward enclosures for the cosine and a superset of the possible exterior-dihedral bins on each incident edge. A row retains a separate set of bins for each incident edge.

For an edge with both endpoints closed, pair an angle row at one endpoint with a row at the other. The two cosine intervals and sets of bins must overlap. Each quadrilateral incident to the edge must have a single state among its seven cyclic markings that produces both rows' corner angles, at the actual cyclic positions in the same face. Reject row pairs that fail either condition. Project the surviving pairs onto the edge's bins for each endpoint row and onto the states for each quadrilateral. At each vertex also propagate the precomputed adjacent-hinge and quadrivalent opposite-hinge relations within each row. Every removed row, bin or face phase lacks necessary support. Stopping propagation early preserves completeness.

The optional triangle experiment tests the three shared dihedrals simultaneously at a triangle with three closed stars. The three pairs of incident dihedrals must form one closed cycle in the three appropriate transition tables. A tuple bound of 512 skips more expensive cases. The default search configuration runs the pair factor.

The frozen sample for the independent V40 test was generated from 192 seeded uniform-child walks in the production neighboring-star tree with all five face classes and the hinge test switched off. Along each path we saved every previously unseen marked fragment having two adjacent closed stars and at least one quadrilateral. This yielded 611 fragments. The all-free test further deduplicates the rooted maps after replacing each quadrilateral by a single unmarked type, leaving 455 maps. It retains the first representative. The half-fixed and all-fixed controls apply to those same representatives. This conditional sample measures cuts at eligible patches.

Reproduce the geometry test from the workspace root with the following commands.

```sh
c++ -O3 -std=c++17 research/pp40_blind/symbolic_growth/factor_audit.cpp -lsqlite3 -o /tmp/pp40-q-factor
gzip -dc output/pp40-blind/symbolic-growth/factor/q-factor.walks.gz | /tmp/pp40-q-factor --unique-shapes
```

To generate a new copy of the frozen input, run `/tmp/pp40-q-factor --sample-v40 192` using the Linux build on -01. The original run used the platform's standard C++ random distribution and the seed in the source. Each sample record contains a packed marked face list and the boundary-vertex mask. The stand-alone angular comparison enforces individual closed stars and one shared marking per quadrilateral before applying any geometric factor. Full-engine results also include additional constraints on open stars and the global curvature population.

The exact positive controls use the ten previously certified marked maps from the independent V4–6 census. At unit and non-unit feasible edge lengths the local filter depends on the face angles alone.

## Universal forbidden patch

The blind sample yielded eight exclusions that require sharing the same quadrilateral identity across the two ends of an edge. Removing irrelevant complete stars leaves certificates using four through eight stars. The smallest certificate uses seven faces, including three unlabelled quadrilaterals. A second checker tries all 343 markings and uses exact real algebraic computations on just the four specified complete stars. It requires no interval transition tables or assumed value of V.

```sh
python3 research/pp40_blind/symbolic_growth/four_star_proof.py \
  output/pp40-blind/symbolic-growth/factor/four-stars.json \
  /tmp/pp40-four-stars-proof.json
```

## Open-star experiment

The open-star lookup unions the unary hinge enclosures over completions of the observed corner multiset, allowing at least one future face per missing sector. On a fully shared edge it intersects those enclosures and requires the same marks at both ends. The independent measurement scans a breadth-first sample of the live symbolic engine, with at most 64 retained states per layer, through 18 faces. It records cuts on sampled states without incorporating them into the search order.

```sh
c++ -std=c++17 -O3 research/pp40_blind/symbolic_growth/partial_bench.cpp -lsqlite3 -o /tmp/pp40-q-open
/tmp/pp40-q-open 64 18
```
