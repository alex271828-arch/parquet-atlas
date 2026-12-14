# Growing a sphere from an entire alternating vertex star

This independent entry point reuses the blind disk generator's face words, disk attachment operation, curvature matching, and rim checks. The distinguished seed consists of all four faces around a point of cyclic type $P,60^\circ,P,60^\circ$. It tests the 57-vertex, twelve-pentagon branch with an unpaired trapezoid. Each numerical face-corona input is independently generated from the five angle words. The proof of coverage and the canonical deletion rule are in [coverage.tex](coverage.tex).

The two oriented gap faces have four choices each. In order, the gap marks are the triangle, the acute corner of A, the acute corner of Z followed by its other acute corner, and its reflected acute corner. Swapping the two pentagons or reversing the entire sphere reduces the sixteen ordered mark pairs to seven orbits. Seed numbers 0 through 6 represent T/T, T/A, T/Z, A/A, A/Z, Z/Z with matching handedness, and Z/Z with opposite handedness.

The mixed oracle requires one point contact and the two ends of one shared pentagon edge. The separated oracle requires three point contacts. The four seed faces remain protected throughout. Closures with no unpaired long base are discarded. `manage.py status` counts closed marked maps up to reflection across all seed orbits. Geometric certification is a separate step.

Compile the prototype and the physical fixture from this directory. The independent disk generator must be present in the sibling `growth` directory.

```sh
c++ -O3 -std=c++17 star_engine.cpp -lsqlite3 -o star_engine
c++ -O3 -std=c++17 fixture.cpp -lsqlite3 -o fixture
./fixture
./star_engine tetra tetra.sqlite 1000 all -
./star_engine octa octa.sqlite 10000 all -
```

The fixture constructs a twenty-triangle sphere with two five-cycles, cones and a triangulated connecting annulus. Its medial sphere has 30 vertices, 20 triangles and 12 pentagons. The normal child generator reconstructs this exact sphere through 28 canonical extensions from its four-face seed. The two smaller fixed-population runs are verified against independent face-rooted exhaustions using the bytes of their complete marked maps. `controls.py` records that comparison and the pilot measurements. The filtered 57-vertex runs use the freshly generated `mixed.survivors` and `separated.survivors` tables.

```sh
python3 manage.py run ./star_engine /var/tmp/pp57-blind/links/all64 ./production --workers 7 --quantum 2000
```

On `-01` the service `pp57-blind-star.service` rotates through all fourteen seed partitions, with at most seven workers. It resumes SQLite transactions after interruption and automatically starts after a reboot. Each database stores the waiting DFS frontier, counts and distinct closures. Reads for the monitor use a snapshot transaction.

```sh
watch -n 10 'python3 /var/tmp/pp57-blind/growth_star/manage.py status /var/tmp/pp57-blind/growth_star/production'
```

A branch finishes when all seven of its databases have an empty frontier. The manifest includes the engine hash, exact oracle-table hashes, both regimes, the seed list and scheduling parameters. The stored configuration also binds each database to the exact oracle contents and seed. The active service and its data are under `/var/tmp/pp57-blind/growth_star`.
