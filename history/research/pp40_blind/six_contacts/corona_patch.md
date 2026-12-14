# Whole-face constraints for the planted six-pentagon search

At a vertex on no pentagon the integer residual curvature is at least one. Every other vertex uses a nonnegative integer amount. If the pentagons collectively repeat C corner incidences, the global sum above these minima is exactly 2−C. A partial face ring can spend at most that much. The face table enumerates every oriented assignment of angular vertex stars around the face, modulo rotations preserving its central angle word. The cyclic order and full degree at each vertex are retained.

Each facet with an isolated pentagon contact sees the alternating 108°, 60°, 108°, 60° link. A nonpentagonal facet cannot contain both endpoints of the common pentagon side: the entire side would then lie in that facet. It already meets the two pentagons. All other restrictions on the number and positions of the pentagon contacts follow directly from the chosen seed. The ring cycle matches the same edge fold at its two endpoints using outward-rounded 24-cell spherical-link tables. Iterating across the opposite sides of each edge eliminates ring options without a partner. An additional propagation from complete facet rings checks the existence of the other incident face rows around each of their vertices. Only necessary conditions are used. All calculations begin with the five angle words.

The row numbering is 0 for six disjoint pentagons, 1 for one point, 2 for a common edge, 3 for points on disjoint pairs, 4 for the two adjacent central contacts and 5 for the separated central contacts. For each row the deployed menu contains all surviving widths and all T, R, P, A, and Z words, both orientations included. The LP diagnostic and optional occurrence experiment have no effect on the six production menus.

The lookup indexes each angular star by its cyclic position in an oriented face row. At a partially specified vertex, all known face corners form one cyclic interval, two intervals, or a closed link. There are at most two open intervals, since three intervals require at least six corners after filling the three gaps. At two intervals their cyclic order is unique up to rotation. For a candidate full star try all placements of those intervals, demanding a minimum of one future corner in each open gap and exactly the prescribed total pentagon incidence. The bitsets from the corners are intersected on one row of the same complete facet. An empty intersection proves that this partial map cannot occur in any strict convex realization. The six P faces must already be present to use the exact pentagon counts.

To generate one table, build corona_factors.cpp and the generic pp57_blind/links/face_support.cpp, run the commands below with P set to the pattern index, and keep the final table as plain text when loading it into C++.

```sh
./gen "$P" "grammar-$P"
./folds "grammar-$P" "rows-$P"
python3 research/pp57_blind/uncovered/marked_corona.py "rows-$P" "menu-$P"
```

Include corona_patch.hpp after the symbolic state definitions. Load one corona_patch::Library per worker from its menu and call allows on a fully planted state. The frozen sample, numerical counts and table hashes are recorded in output/pp40-blind/six-contacts/corona/receipt.json. A synthetic oracle generated from closed spheres tests marked R, A and Z, degree-five vertices with open sectors, isolated/edge contacts and simultaneous rotations/reflections. The oracle submap controls test the indexing code independently of geometry classification.
