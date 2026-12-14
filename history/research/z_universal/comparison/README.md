# Shared vertex growth for pass Z

This is a single-worker experiment. Its inputs are the face counts and the five angle words. Run from the project root with Python 3.10, Z3 and a C++17 compiler supporting unsigned 128-bit integers.

```sh
python3.10 research/z_universal/comparison/shared_growth.py \
    --budget 9,1,9,3 --output output/z-universal/shared-growth-21.json
```

The four counts are triangles, rectangles, oblique quadrilaterals and pentagons. Both oblique words are available subject to the requirement of at least two trapezoids. Use `--exact T,R,A,Z,P` to prescribe the split. Each option may be repeated. For example, the following run covers seven distinct 16-vertex inventories in a single batch.

```sh
python3.10 research/z_universal/comparison/shared_growth.py \
    --budget 14,2,5,0 --budget 12,2,6,0 --budget 10,2,7,0 \
    --budget 8,2,8,0 --budget 6,2,9,0 --budget 4,2,10,0 --budget 2,2,11,0 \
    --angular-only --output tmp/z-universal/shared-16.json
```

## Why the search covers each requested type

1. **Grow one vertex at a time.** A job specifies the face counts and the numbers of vertices of degrees three, four and five. The existing angular routine generates the allowed collars and selects a required class for the root of each job. In each completed map, take its least collar in that class. Starting there, choose a free half-edge with the fewest possible partners. Its other end must be an existing free half-edge or a new vertex with a marked cyclic star. Try both possibilities, including every permitted partner. Each partial face must occur consecutively in some allowed collar. If it can only close, join its ends.
2. **Share the growing map.** One bit per job records which inventories still fit the current branch. Adding a star charges its degree, angles, and angular defect against all the budgets at once. The code checks that each additional linear cost is nonnegative on every available star. Presence in a collar menu and membership in the root class have separate masks. An earlier collar excludes a job only when it was a root alternative for that job. Final counts must agree exactly. A batch can hold up to 64 jobs.
3. **Test folds at each step.** Cover each vertex link by outward-rounded boxes for all its incident dihedral cosines together. At a vertex, keep boxes meeting the current domain of every incident edge and project them back to the edges. Propagate each shrinkage to the other endpoint until stable. Before adding a vertex, check both incident face paths with the proposed crease. The true angles of a realization always lie in a surviving box. Unions of fold masks across jobs can admit extra angular candidates. Degenerate limits also survive interval tests. Exact geometry makes the final decision.

The program identifies closed maps by their corner-labelled canonical traversal, including reflection. A search cutoff is charged separately to each job at each root. A cutoff or an unresolved geometry decision leaves the result open. With `--angular-only` only `sewing_exhausted` can be true. Intermediate map counts can depend on fold resolution and grouping. Compare realized types for a classification.

## Replaying the benchmark

```sh
python3.10 research/z_universal/comparison/check_shared_growth.py \
    output/z-universal/shared-growth-21.json --compare
```

Omit `--compare` for just the exact last-crease check. This reuses the four already forced folds and determines the fifth independently by eliminating a nonsingular block in the Gram matrix of the five rays. The comparison runs four uncapped searches with identical initial 128-cell collar tests. It varies `--batch-size` between 1 and 64 and `--grid` between 0 and 128. Grid zero disables joint propagation during growth. All four still enforce the original per-face fold limits. The checker compares the full canonical codes within each pair of runs.

The CLI defaults to 128 cosine cells and the same number of subdivisions per free link parameter. For a smaller regression, use `--through 9` with no face counts. The original whole-pass runner and its package are unchanged.

## Supplementary geometry for the seven 16-vertex inventories

The separate and shared searches both produced 25 angular maps. The first metric run excluded 16 and timed out on nine. Seven of those nine yielded exact distance witnesses in a separate run. Another was a square antiprism with a square frustum at each end. Its two unit squares have circumradius $1/\sqrt{2}$ and separation $2^{-1/4}$. Scale the end squares by $1/2$ and move each outward by $\sqrt{2}/4$. The saved coordinates verify every strict support inequality.

The final exclusion uses a short argument for the map whose identifier begins with `244f16cf`. The triangles $045$ and $475$ are equilateral and share $45$. Normalize their sides to one. The rectangles $0123$ and $(7,14,15,9)$ are parallel since the intervening trapezoids carry each of the two base directions to the other rectangle. Put vertex 0 at the origin, with the positive coordinate axes along $01$ and $03$. Write $H$ for the distance between the rectangles. The trapezoid angles give

$$
v_4=(p,-1/2,h),\quad v_5=(1/2,-q,k),\quad v_7=(1,-1,H).
$$

Indeed $48$ is parallel to $03$, so $47$ has second component $-1/2$. Likewise $56$ is parallel to $01$, so $57$ has first component $1/2$. Both rectangles are strict supports, hence $0<h,k<H$. Twice the dot product at the tip 0 and twice the dot product at the tip 7 must both equal one. This gives

$$
p+q+2hk=1,\qquad 2-p-q+2(H-h)(H-k)=1.
$$

Adding the two equalities contradicts strict support. The supplementary verdicts and the original timeout counts are in `output/z-universal/shared-growth-16.json`. The following check generates the angular list from scratch, compares the full canonical traversals, and checks the stored witnesses and exclusions.

```sh
python3.10 research/z_universal/comparison/check_batch16.py \
    output/z-universal/shared-growth-16.json --regenerate
```

## Timing across face inventories

The timing drivers give a single inventory all the requested workers before moving on to the next one. Each inventory combines its degree histograms. The broader question of sharing work across different face counts is separate. The two initial samples are independent of earlier classifications. The 64-group sample exactly reuses the selection in the earlier whole-pass pilot. The second takes one draw in each of the 14 nonempty ranges of vertex and pentagon counts and adds a control and two stress tests.

The following commands use the project root and a dedicated output directory on Linux. The C++ programs parse the same table as the single-worker search. The first assigns a complete root to each available worker. The second lets workers share subtrees within a root once the queue of fresh roots empties.

```sh
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=research/z_universal/comparison
work=tmp/z-universal/scaling-replay
mkdir -p "$work"
python3 "$d/sample_inventories.py" --output "$work/sample.json"
python3 "$d/sample_inventories.py" --repeat-pilot --output "$work/plan64.json"
g++ -O3 -std=c++17 -DWIDE_FOLDS "$d/parallel_vertex.cpp" -o "$work/grow"
g++ -O3 -std=c++17 -DWIDE_FOLDS "$d/split_vertex.cpp" -o "$work/split"
python3 "$d/scale_growth.py" "$work/sample.json" --out "$work/run" --worker "$work/grow" --workers 32 --seconds 20
python3 "$d/scale_growth.py" "$work/plan64.json" --out "$work/pilot64" --worker "$work/grow" --workers 32 --seconds 10 --metric-ms 10000
python3 "$d/retest_scaling.py" "$work/run/results.json" "$work/pilot64/results.json" "$work/retest.json"
mkdir -p "$work/retest/menu"
cp "$work/pilot64/menu/"*.json "$work/retest/menu/"
cp "$work/run/menu/"*.json "$work/retest/menu/"
python3 "$d/scale_growth.py" "$work/retest.json" --out "$work/retest" --worker "$work/split" --workers 32 --metric-ms 10000 --metric-limit 96
python3 "$d/scaling_report.py" "$work" "$work"
```

The repeated pilot has equal weights. Each stratified observation has weight equal to the fraction of the population in its cell. Controls, stress tests and retests carry zero weight in the two estimates. No cutoff is counted as successful. The follow-up plan selects underutilized cases by their measured CPU usage, so it can vary from machine to machine.

Growth time excludes preparation, table loading and exact geometry. CPU seconds sum worker time over all cores. The 32-core one-day allowance is 2,764,800 CPU-seconds for 59,116 groups. Multiplying a capped sample mean by 59,116 gives a diagnostic for separate group processing. It leaves out the unknown tail and carries sampling uncertainty. A sample covers particular inventories within the strata defined by vertex and pentagon counts. It does not exhaust the strata themselves.

Each line of a `.roots` file records the root index, nodes visited, rooted maps, completion flag, elapsed worker time, requested job mask, unfinished job mask, number of job visits including shared work, and rejections at the joint-fold test. Timed-out and untouched roots keep all requested jobs open. The driver only canonicalizes maps when angular growth finished and the output fits the record limit. It sends small sets of those maps to the geometric tests. A blank count in the CSV indicates that no verdict was available. Geometry can remain open after angular growth finished.

## Sharing across different face counts at 39 vertices

The benchmark in `inventory_overlap.py` accepts one to three inventories at fixed vertex and pentagon counts. It passes all active degree histograms to the same vertex search. For the timing experiment only, a counter records the subset of face inventories still active on entry to a node. Each row of `by_vertices_and_subset` corresponds to a vertex count. Column 3, for example, counts visits with the first two inventories still active and the third absent. A visit may fail a test at that node. The first inventory retains its original root order. Merging collar tables can weaken fold bounds or change the order of branching, so shared visits alone do not measure savings.

For a comparable amount of work, `--frontier 18` visits every starting collar and stops a branch on entry to its first state with 18 vertices. It marks the affected root incomplete. With the default frontier of zero the search continues to rejection or closure unless it reaches the time limit. The small 16-vertex control compares complete sets of canonical candidate maps. The full-depth window uses roots 4 through 34 inclusive in the three nearby inventories, with the entire list of 300 roots retained for the least-root convention. This particular interval was selected because the central inventory completed it between two interrupted roots. It is a conditional timing.

To replay from the project root on Linux, use a scratch directory. These commands assume the same Python environment as the previous benchmark. Each invocation uses all requested workers. The original and nearby comparisons can be run on different machines.

```sh
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=research/z_universal/comparison
w=tmp/z-universal/overlap-replay
mkdir -p "$w"
g++ -O3 -std=c++17 -DWIDE_FOLDS -DTRACK_INVENTORIES "$d/split_vertex.cpp" -o "$w/front"
g++ -O3 -std=c++17 -DWIDE_FOLDS "$d/split_vertex.cpp" -o "$w/split"
measure_overlap() {
    python3 "$d/inventory_overlap.py" --worker "$w/front" "$@"
}
compare_prefixes() {
    measure_overlap all18 11,4,14 "$2" "$3" --out "$w/$1" --frontier 18 --seconds 150
    measure_overlap x18 11,4,14 --out "$w/$1" --frontier 18 --seconds 150
    measure_overlap y18 "$2" --out "$w/$1" --frontier 18 --seconds 150
    measure_overlap z18 "$3" --out "$w/$1" --frontier 18 --seconds 150
}
compare_prefixes original 9,12,7 3,14,8
compare_prefixes near 9,4,15 13,4,13
python3 "$d/overlap_window.py" --worker "$w/front" --out "$w/near"
```

For the full timing report also run the following controls. The two four-minute timings can leave open roots. Their node totals vary with processor speed and scheduling. The block check compares completed roots with the baseline wherever both have finished.

```sh
echo '{"controls":[],"samples":[{"id":"p26","group":[39,9,3,14,8]},{"id":"p27","group":[39,9,9,12,7]},{"id":"p28","group":[39,9,11,4,14]}],"stress":[]}' > "$w/plan.json"
python3 "$d/scale_growth.py" "$w/plan.json" --out "$w/single" --worker "$w/split" --workers 32 --seconds 240 --metric-limit 0
measure_overlap mixed 11,4,14 9,12,7 3,14,8 --out "$w/single" --seconds 240
small_control() {
    measure_overlap "$@" --vertices 16 --pentagons 0 --out "$w" --workers 4 --seconds 0
}
small_control a 4,2,10
small_control b 8,2,8
small_control c 12,2,6
small_control abc 4,2,10 8,2,8 12,2,6
python3 "$d/check_inventory_overlap.py" "$w" "$w/summary.json"
```

## Completion timing and the cost of the long searches

The 39-vertex run uses `scale_growth.py` with `--seconds 0` and an optional progress log. The search itself is unchanged. A progress observation counts completed tasks and periodically sampled work inside active tasks. It may lag during many short tasks. The closing root receipts provide the exact counts.

```sh
d=research/z_universal/comparison
w=tmp/z-universal/complete-39-replay
mkdir -p "$w/complete"
g++ -std=c++17 -O3 -DWIDE_FOLDS -DZ_TIMING_LOG "$d/split_vertex.cpp" -o "$w/split"
Z_TIMING_LOG="$w/complete/progress.log" python3 "$d/scale_growth.py" \
    output/z-universal/overlap-39-receipts/plan.json --out "$w/complete" \
    --worker "$w/split" --only p28 --workers 32 --seconds 0 --metric-limit 5000 --metric-ms 60000
```

The separate timing estimator uses the same C++ node expansion as the depth-first run. At each depth, take a uniform sample without replacement from all children of the retained parents. If there are M children and m are kept, multiply their common weight by M/m. Conditional on the previous level, the expected weighted count of any descendant set is preserved. Summing over depths estimates node visits. No candidate, rejection, or exhaustion result comes from this procedure. Sampling can miss rare and particularly expensive branches.

The primary survey selects a seeded random sample of the N face inventories within each of the 380 strata of fixed V and P. The sample size is N/32 rounded up. It repeats the tree sample six times per inventory with a width of 4,096. The follow-up uses an independent seed in the high-cost region with no rectangles and at least 40 vertices. It samples one inventory in four, rounded up in each stratum, with eight repetitions. The follow-up contribution replaces the estimate for that region in a sensitivity calculation. The main estimate always stands on its own. The throughput range comes from full depth-first workers on large workloads. It is a planning scenario, with no statistical coverage guarantee.

```sh
g++ -std=c++17 -O3 -DWIDE_FOLDS "$d/estimate_growth.cpp" -o "$w/estimate"
python3 "$d/stratified_timing.py" --out "$w/survey" --worker "$w/estimate"
python3 "$d/timing_tail_plan.py" "$w/tail-plan.json"
python3 "$d/stratified_timing.py" --out "$w/strict-r0" --plan "$w/tail-plan.json" \
    --worker "$w/estimate" --seed growth-r0-check --reps 8
```

The 32 follow-up timings in the smaller pilot use `estimate_inventory_cost.py` with 16 repetitions of width 8,192. Comparing estimates with the actual node counts of finished controls tests the estimator on those cases. `timing_projection.py` reads the saved surveys and checks matching root counts in repeated depth-first searches. Only the completed depth-first worker can validate a negative angular result.

## Old five-face queue

The saved Parquet Queue Sweeper 1.5 run on the second machine is a different algorithm. It grows triangles, pentagons and quadrilaterals, delaying the assignment of each quadrilateral to a rectangle, parallelogram or trapezoid. It covers the entire five-face budget. This experiment never resumed its supervisor or modified its SQLite data. The overlap with the final catalogue is checked separately, after the search. The catalogue never enters branch selection.

For replay, sample the job IDs of a stopped checkpoint uniformly without replacement, ignoring holes in the ID range. Run the original admission filter on unscreened fragments. Give each survivor at most 15,104 visits, approximately the historic mean of one search slice. Filter each remaining continuation once. This approximates the time-sliced search. Exact ordering of queue transitions is irrelevant to the offline measurement. The following commands assume the archived C++ source tree and dependencies of version 1.5, and a fresh working directory.

```sh
src=/opt/parquet-queue-sweeper-1.5
run=/var/lib/parquet-runs/queue-sweeper-1.5-five-20261211
d=research/z_universal/comparison
python3 "$d/sample_five_queue.py" "$run" jobs.txt
g++ -O3 -march=native -std=c++17 -pthread -I"$src" $(pkg-config --cflags flint) \
    "$d/five_replay.cpp" -lflint $(pkg-config --libs flint gmp) -o five_replay
./five_replay jobs.txt 15104 32 > sample.csv
python3 "$d/five_generations.py" --worker ./five_replay
```

Each subsequent generation samples at most 384 screened survivors uniformly, carrying the expansion weights forward. The replay repeats initial slices with surviving children to recover the actual records, verifies the counters, and charges their original time just once. CPU time divided by 32 is an idealized scheduling estimate. Every generation uses a new sample from its own child population. Extrapolating a single reproduction ratio indefinitely would give a misleading completion time.

The optional joint link test in `five_joint.py` uses the same 128-cell charts as the vertex engine. It keeps a common fold domain on each edge and a common set of allowable words on each quadrilateral. For a boundary chain it allows every missing suffix that could complete the vertex. It leaves vertices with several disconnected chains unconstrained. It tests the fully labelled catalogue as a positive control and then measures the screen on the saved fragments. The separate option `FIVE_LENGTH_INTERVAL=4` applies the original exact positive-length test within a replay slice each time the fragment gains a multiple of four faces. An inconclusive length test always retains the branch.

### Two trials of the saved queue

The initial 4,096 items use job seed 155291 and descendant seed 20261212. A second independent replay in a separate directory uses 778703 and 1293815, respectively. The starting population is the same in both experiments. No job from either simulation is returned to the queue. To reconstruct the summaries from the saved job records and per-job counters, run from the project root.

```sh
d=research/z_universal/comparison
o=output/z-universal
r="$o/timing-receipts"
python3 "$d/five_queue_report.py" "$r/replay" "$r/status.json" 15104 "$o/five-queue-report.json"
python3 "$d/timing_projection.py" "$r" "$o/timing-projection.json"
```

### Topology sampling from scratch

The baseline for this comparison is the delayed C++ topology search without any extra queue checks. The alternative roots at the long base of one mandatory trapezoid. Its orientation points from one acute corner to the other. Among these two oriented flags per trapezoid, prefer the highest degree of the starting vertex, then the least cyclic face-size word from that flag, then the least breadth-first code. A marking can be removed once it gives a better flag than the root in every completion. Stop prefix comparison at the first unknown twin. At least one orientation of every realized map attains the selected minimum.

For testing, both versions actually complete the small search through 9 and 12 faces, resolve markings and compare the full canonical candidate keys containing Z. The topology estimator separately samples both trees at the unrestricted 92-face cap. At each depth it records the retained count and the number of admissible children. This allows the weighted visit count to be recomputed independently. The large tests omit final marking and realization. A second build tests the native root with and without applying the queue predicates after every eight branching decisions. That build omits the archived forbidden disks. It needs no historical candidates or queued jobs.

```sh
src=/opt/parquet-queue-sweeper-1.5
d=research/z_universal/comparison
compile_tree_trial() {
    c++ -O3 -march=native -std=c++17 -pthread -I"$src" $(pkg-config --cflags flint) \
        "$d/five_tree_cost.cpp" -lflint $(pkg-config --libs flint gmp) "$@"
}
compile_tree_trial -o five_tree
./five_tree 9 --control > tree-control9.txt
./five_tree 12 --control > tree-control12.txt
./five_tree 9 4096 1 2 714 > tree-small.csv
./five_tree 92 4096 32 32 677324 > tree-large.csv
compile_tree_trial -DFIVE_EARLY_SCREEN=8 -o five_screen8
./five_screen8 92 256 32 32 324931 > tree-screen8.csv
```

### Optional residual curvature check

The switch `-DZ_HOLE_BUDGET` in the vertex search checks each complementary disk separately. If a disk has k unpaired half-edges, the additional vertices inside have total defect 360 + 180k minus the sum of the known exterior face angles along the boundary, in degrees. A disk with zero remaining defect admits only pairings. A disk with positive remaining defect needs attachments to at least three distinct existing vertices by three-connectivity. The test also checks the Euler characteristic and rules out pairing half-edges across disks. The six paired sensitivity runs with and without this switch used width 2,048 and eight repetitions on the same inputs. They are separate from both surveys and the full completion timing.
