# Pass Z with eleven or twelve pentagons

Run from the CRP project root. The directory contains two independent experiments and a comparison with the recorded catalogue. Only the comparison reads any previously listed PP. Python 3.10 suffices for the Python scripts. All counts of types identify reflection.

## How to reproduce the nine observed parents

The two-page [mathematical note](../../../output/pdf/pass-z-nine-parents.pdf) gives the contraction and the proof of the local propagation bound. The [selection counts](../../../output/z-universal/pentagons/identification.json) include a breakdown by the presence of rectangles.

```sh
d=research/z_universal/pentagons
o=output/z-universal/pentagons
mkdir -p "$o"
python3 "$d/compare.py" > "$o/comparison.json"
python3 "$d/collapse.py" > "$o/cores.json"
python3 "$d/matching.py" > "$o/matching.json"
python3 "$d/identify.py"
```

The input is `output/parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz`. The earlier project script `research/parquet_c5_z_binary_parents.py` sought one three-dimensional coarsening, allowing some pentagons to disappear. Here we require every pentagon to survive. The first solver enumerates every binary solution on each map with that condition. The second independently chooses the short base or the two legs at every trapezoid and a pair of opposite sides at each rectangle. It checks agreement, the matching property, and the canonical parent distribution. Each catalogue parent is compared with explicit constructions by a second map invariant. The suffix R means the source has at least one rectangle. The selected parent always has none. In the JSON, selected_high counts the subset with at least 40 original vertices.

The comparison also tests two other ways to extend the triangulation experiment. Splitting every quadrangle with one diagonal and keeping formal vertex valences succeeds on only one map in each of the two rectangle-free strata. For the integral triangular grid of `research/pp57_blind/lattice/reduction.tex`, start at one and increase every long side to at least the sum of its short side and leg. This gives lower bounds on integral side lengths. An integral pentagon cap of side lengths l has area in unit triangles

    sum_i l_i (l_{i+2} + l_{i+3} - l_i) >= 5 + 2 sum_i (l_i - 1).

Along the segment from all ones each partial derivative is twice the corresponding parenthesis and is at least two by the strict integral cap inequalities. This permits lower-bounding the area without requiring the lower-bound lengths themselves to form a cap. The resulting vertex bound uses Euler before any further subdivision. Such lower bounds rule out extending the order-92 cutoff to the entire recorded set by this particular construction.

## Pentagon arrangements from the angle words

```sh
d=research/z_universal/pentagons
o=output/z-universal/pentagons
python3 "$d/contacts.py" --output "$o/contacts.json"
python3 "$d/contacts_trees.py" --compare "$o/contacts.json" --output "$o/contacts_trees.json"
python3 "$d/contacts_gaps.py" --compare "$o/contacts.json" --output "$o/contacts_gaps.json"
python3 "$d/contacts_gaps_trees.py" --compare "$o/contacts_gaps.json" --output "$o/contacts_gaps_trees.json"
```

See the [contact census](../../../output/z-universal/pentagons/contacts.pdf) for the angular argument and counts before the local gap test. The additional test excludes three consecutive 60-degree sectors on a boundary circuit of more than three edges. An independent series computation counts contact forests with and without that condition. The forest counts include geometrically impossible configurations. They quantify the size of this stage of a proposed search.

The C++ pilot uses the project's symbolic face-growth code, one joint marking per quadrilateral, with corner and shared-fold tests. The local mode uses only per-vertex gap bounds in addition to that code. The regions mode tests whether the possible boundary turns of a component can accommodate the other connected components, checks a necessary ear condition on empty disks and gives priority to forced sectors. Both the tests and the order change. The two versions can therefore have different branches at equal depth. Multiple unvisited disjoint pentagons are interchangeable. Counts in this experiment are paths through the search tree before expanding the next node, without full isomorphism reduction. The pilot includes both paired and unpaired long bases.

```sh
d=research/z_universal/pentagons
w=tmp/z-universal/pentagons
o=output/z-universal/pentagons
mkdir -p "$w" "$o/growth"
c++ -O3 -std=c++17 "$d/fill_cost.cpp" -lsqlite3 -o "$w/fill"
for mode in local regions; do
    for v in 60 56 54; do
        case "$v" in
            60) set -- 60 12 0 -1 ;;
            56) set -- 56 11 0 -1 ;;
            54) set -- 54 12 6 15 ;;
        esac
        "$w/fill" "$@" 0 7 1 "$mode" > "$o/growth/depth7$mode$v.csv"
        "$w/fill" "$@" 512 28 8 "$mode" > "$o/growth/$mode$v.csv"
    done
done
python3 "$d/growth_report.py" > "$o/growth.json"
```

The first two cases have disjoint pentagons. The eleven-pentagon case has one extra vertex. At 54 vertices the pilot uses just one particular chain of seven pentagons with six point contacts and five isolated pentagons, with 38 triangles and 15 quadrangles. A width of zero means exact depth-first counts. Positive width uses uniform reservoir sampling at each level and multiplies weights by the inverse retained fraction. The eight trials are noisy diagnostics. Their cumulative totals through depth 27 include the root and earlier levels for extinct trials. They do not certify an exhaustion or forecast a runtime.

## Paired long bases from the angle words

This extends the [57-vertex construction](../../pp57_blind/README.md) to twelve pentagons, no rectangles, 40 through 60 vertices, and at least one trapezoid. When each long base is shared with another long base, set these edges to two and every other edge to one. The face equations hold. Cone each P to a new five-valent center in the auxiliary triangulation. Each trapezoid pair gives a six-cycle coned to a six-valent center. Split each A on its short diagonal. Every original vertex has degree six by the defect budget, and touches a pentagon. The six-valent vertices missing a five-valent neighbor are therefore exactly the centers of trapezoid pairs. They must be independent. With m pairs, Euler gives T + 2(A + Z) = 2V - 40, whence 1 <= m <= (V - 20)/2 and the triangulation has order V + 12 + m between 53 and 92. This construction is a necessary test on the map. It does not assert flatness of the hexagons in space.

The saved output suffices to repeat the rotation, incidence, uniqueness and count checks in a few seconds. The audit reads the input counts from the generator log. An independent generation requires the project's copy of Buckygen 1.1.

```sh
d=research/z_universal/pentagons
w=tmp/z-universal/pentagons
o=output/z-universal/pentagons
mkdir -p "$w" "$o"
cc -O3 -I "$d" '-DPLUGIN="paired.h"' tmp/pp-finite/buckygen-1.1/buckygen.c -o "$w/paired"
"$w/paired" -IhS53 92 > "$w/paired.pc" 2> "$o/paired.log"
gzip -c "$w/paired.pc" > "$o/paired.pc.gz"
python3 "$d/audit_pairs.py"
```

Of 27,290,369 generated triangulations, 1,014,886 satisfy the size bounds and 7,981 satisfy the incidence rule. All 7,981 also pass the simultaneous elementary diameter-intersection test. Each still requires a geometric decision unless covered by a separate proof. None of the 410 recorded rectangle-free twelve-pentagon types has all long bases paired.

## Ten pentagons and smaller strata

The [seven-page note](../../../output/pdf/pass-z-ten-pentagons.pdf) gives a conditional geometric proof for ten pentagons, the remaining hypotheses and a separate comparison with the saved catalogue. The proof invokes local bounds from the [earlier contraction theorem](../../../output/pdf/pass-z-contraction-theorem.pdf). Run these commands from the project root.

```sh
python3.10 research/z_universal/pentagons/ten_bounds.py
python3.10 research/z_universal/pentagons/ten.py > output/z-universal/pentagons/ten.json
```

The [interval comparisons](ten_bounds.py) need python-flint and use no saved maps. The [catalogue experiment](ten.py) checks the zero, one and two lengths on each included map. It verifies agreement, matching, the quotient and its isomorphism up to reflection to an independently generated map with selected pentagonal pyramids. It also runs the earlier binary selection test for ten pentagons. In the [output](../../../output/z-universal/pentagons/ten.json), sites are zero-based face indices in the models from identify.py, and faces lists the canonical cycles of vertex and angle pairs. The two rectangular ten-pentagon examples are included. For seven through nine pentagons the comparison covers only rectangle-free examples with the listed stars. An absence from the comparison cannot exclude a map.

The [source](ten.tex) compiles with Tectonic. Use `tectonic --outdir tmp/z-universal/ten research/z_universal/pentagons/ten.tex` with that directory present.

## The pentagon and apex conjecture

[Two-page formulation and test results](../../../output/pdf/pass-z-apex-conjecture.pdf) · [AMS-LaTeX](apex_conjecture.tex) · [Catalogue test](apex_conjecture.py) · [Counts](../../../output/z-universal/pentagons/apex_conjecture.json)

From the project root run `python3.10 research/z_universal/pentagons/apex_conjecture.py` to reproduce the counts. The script checks the maps for every case with p + u = 12, including the belt cases. It cuts off the apices combinatorially using a common midpoint on each edge of length two, then compares with the four source maps. It also checks the two recorded rectangular strips at ten pentagons separately. These strips are excluded from the equality totals. No geometric fold test or assertion of completeness is made by this script.

## Conditional apex rigidity

The [apex rigidity proof](../apex/README.md) proves regularity and the four-source reduction under the equality hypothesis in the absence of rectangles and 3356. The [exclusion of 3356 and the rectangle argument](../no_h/README.md) complete the reduction at equality. The [inverse construction](../openings/README.md) enumerates those types independently. The [eight-pentagon theorem](../forced/README.md) establishes the threshold without rectangles.
