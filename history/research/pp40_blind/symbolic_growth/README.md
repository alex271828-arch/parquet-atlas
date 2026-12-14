# Five-face enumeration with symbolic quadrilaterals

The search attaches triangles, quadrilaterals and pentagons. A quadrilateral has one variable shared by its four corners. With bits numbered from zero, its choices are R, A in both rotations, and Z in four rotations. In angle indices 0,1,2,3 for 60°,90°,108°,120°, the seven words are `1111 0303 3030 0033 0330 3003 3300`. The next frontier edge depends only on the embedded topology: finish the current star, then prefer a vertex touching the greatest number of completed neighbors. Every feasible rooted topological attachment history is therefore searched once. The hole representation and its coverage proof are in [the neighboring-star engine](../star_growth/README.md).

## Running

```sh
c++ -std=c++17 -O3 research/pp40_blind/symbolic_growth/symbolic_engine.cpp -lsqlite3 -o symbolic-engine
./symbolic-engine 40 all V40.sqlite 50000 --hinges
```

Repeated invocations with the same database and options advance the DFS. `--shard=i/n` assigns the ordered cut at four faces to disjoint workers by index modulo `n`. Each worker uses its own database. Merge final maps by their canonical binary keys, discarding duplicates across roots and shards. The unsharded run begins at the single-face roots. The scanner never reads lists of realizations or classified PPs. A fixed five-entry composition can replace `all`, in T,R,P,A,Z order. `--no-flow` disables the angular circulation test for comparison. SQLite transactions protect the open topology and its remaining Q domains together with already saved findings.

## Constraint propagation and closure

For each vertex, list the angular tuples still possible on the incident faces. At an unfinished vertex, each distinct open sector must have room for at least one further face. Keep only tuples that extend to an admissible degree, angular deficit and pentagon multiplicity. The per-vertex tables and the shared per-face variables successively remove unsupported values. When two completed stars share an edge, the corresponding tuple pair must admit the same dihedral interval and angular-cell values. Both endpoint tuples must allow the same orientation of each incident Q. Within a star, neighboring and opposite hinge cells also have to support one another. All rounded bounds used by the hinge tables are outward. The boundary test permits only cyclically compatible side choices in each hole. The curvature matching test assigns the current vertices distinct slots of one admissible global population. With flow enabled, an additional lower-bounded circulation checks joint loads on Q corners. Every real completion meets these necessary conditions.

The stored mask of a Q is a marginal domain. Some combinations of the surviving masks can remain infeasible together. No open node is reported as a map or counted by multiplying its mask sizes. At a closed topology the search branches on the smallest nonsingleton Q domain, propagates after each choice, and constructs each surviving fully marked map. The original exact curvature-population and closed-star hinge filters are applied again. The canonical key includes every face type and marked corner, up to mirror equivalence. A saved map is a candidate for geometric certification.

Counters distinguish expanded topology nodes, proposed/rejected topology children, closed topologies, rooted surviving markings, distinct completed marked maps and waiting topologies. A returned cloud of open states or a partially searched shard is not an exhaustive census.

Two optional filters can be selected separately. `--parity` uses the rectangle-incidence parity equations at completed vertices with the available curvature budget. `--triangle-factors` couples all three endpoint-star alternatives around a triangular circuit and requires `--hinges`. Both are off by default. The checkpoint configuration distinguishes all four choices. `optional_bench.cpp` can replay each option on the same saved topology roots and inherited Q masks.
