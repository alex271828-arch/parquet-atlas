# Direct enumeration of rectangle-free pass Z

[Driver](probe.py) · [C++ growth](probe.cpp) · [Closure checks](probe_check.py) · [Saved runs](../../../output/z-universal/strict/probe)

The target is a convex polyhedron with maximal facets T, A, Z, P and at least one Z. Both orientations are identified. The pentagon count is p. A free vertex belongs to no pentagon. An apex has star 33333.

## Completed searches

The first four roots exhaust the class with a free nonapex. For p = 0 this is the entire class, since the obtuse corners of Z are free and cannot be apices. For p = 1,2 the table excludes the separately treated class with every free vertex an apex, which includes the case of no free vertices.

| p | Growth nodes | Distinct angular candidates | Positive lengths | Types | Output |
|---:|---:|---:|---:|---:|---|
| 0 | 2,229 | 35 | 12 | 10 | [Control](../../../output/z-universal/strict/probe/probe-0-0-raw-exact.json) |
| 1 | 54,207 | 7 | 2 | 1 | [Frustum and pyramid](../../../output/z-universal/strict/probe/probe-1-1-raw-exact.checks.json) |
| 2 | 2,609,404 | 153 | 12 | 2 | [Joined frusta and the longitudinal roof on J62](../../../output/z-universal/strict/probe/probe-2-2-raw-exact.checks.json) |

A separate [run at 333](../../../output/z-universal/strict/probe/probe-1-12-raw-exact-333.json) covers 1 through 12 pentagons together. It terminates in 171 nodes without a closed candidate. The three survivors for p = 1,2 are among the thirteen constructions. The [geometric converse](roofs/README.md) now covers all pentagon counts, including the nine roofs and one triangular frustum at p = 3 through 7. No continuation of this raw search is required for the proof.

## Coverage

1. Generate cyclic stars from the angles 60, 108 and 120 degrees. A star has total below 360 degrees, and its largest angle is less than half its total. A free nonapex has one of four stars. Start with the first one present in the order 333, 366, 3333, 3336. Earlier choices are forbidden from then on. Each of the four is equivalent to its reverse. To include the rest of the alphabet, the whole search then tries 33333. Without any free vertex there must still be a vertex containing a pentagon and an obtuse corner of a Z. The five possible stars up to rotation and reversal are 356, 566, 556, 3356 and 3536.
2. At a star with j pentagon sectors, the defect is 12j + 60k degrees with k a nonnegative integer. Its total over the sphere gives two quotas, 5p pentagon corners and 12 − p units of k. The search carries every compatible value of p together. A new vertex pays its full cost immediately. No face inventory or list of known maps is needed.
3. Pick one unpaired edge end with fewest choices. Pair it either with a free end already present or with each possible rotation of a new star. Both adjacent face paths must extend to allowed cyclic words. The [shared engine](../comparison/vertex_growth.cpp) checks this with its collar tables, propagates joint outer enclosures of folds and tests the curvature remaining in each complementary disk. The three-port test applies once there are at least three old vertices. Every completion supplies one of the partners tried at each step. There is no need to repeat the same step starting at another edge end.
4. Require a sphere with proper facet intersections and at least two Z faces. Oriented unit tangents cancel on all other faces and leave one nonzero vector per Z, so a single Z is impossible. Canonicalize full angle-labelled maps with both orientations. Test exact positive face closure allowing all side lengths.
5. For p = 0 use the [pentagon-free decision](pure/pure.py). All ten answers agree as maps with the independent plantri control. For p = 1,2 follow an interval through each [quadrivalent component](probe_quads.py), then intersect [all rotated vertex charts](probe_links.py). An exclusion requires an empty domain or contradictions on every subinterval of the starting range. A subdivision limit leaves the map in play. The two tests reject 0 and 1 maps at p = 1, and 7 and 3 at p = 2. Only after rejection is complete, compare survivors to freshly generated [positive constructions](construct.py) with the existence arguments in [roof.tex](roof.tex) and [end.tex](end.tex). An unmatched map remains open.

The exact runs use depth-first search. A separate unsampled breadth traversal produced identical totals and identical sets of positive-length maps. These checks share the same local pruning code. The earlier plantri enumeration uses a different growth procedure.

## Timing samples

The four-root search leaves its largest difficulty in the last root, 3336. The following rows concern only that root, with 333, 366 and 3333 forbidden. Each row is based on five trials of width 512. The values are estimated search nodes, before any final metric work.

| p | Minimum | Median | Maximum |
|---:|---:|---:|---:|
| 3 | 5.5 × 10⁷ | 1.17 × 10⁸ | 2.5 × 10⁸ |
| 4 | 3.0 × 10⁹ | 7.15 × 10⁹ | 1.3 × 10¹⁰ |
| 5 | 6.1 × 10¹⁰ | 2.16 × 10¹¹ | 2.7 × 10¹¹ |
| 6 | 8.3 × 10¹² | 1.16 × 10¹³ | 3.7 × 10¹³ |
| 7 | 4.4 × 10¹³ | 4.52 × 10¹⁴ | 5.1 × 10¹⁴ |

At each breadth level the sampler keeps a uniform reservoir of children without replacement and multiplies the inherited weight by the ratio of children seen to children kept. The range is descriptive. It supplies neither a lower bound nor a confidence interval. A second [sample with all ten roots](../../../output/z-universal/strict/probe/probe-1-12-raw-384-4-whole.json) covers the target with 1 through 12 pentagons, ignoring the structural theorems. Even one branch, rooted at 3356 after the eight earlier exclusions, has a median estimate of about 8 × 10²⁰ visits. This is a warning about this growth order and these filters.

## Reproduction

From the project root use Python 3.10 with the packages in [README.md](README.md) and a C++17 compiler. The default work directory is tmp/z-universal/strict-trial. Run the commands sequentially. The raw option retains the 533, 536 and 556 stars. Without it the earlier trivalent tests are assumed and the separate pentagonal frustum must be restored for a whole census.

```sh
cd research/z_universal/strict
d=../../../tmp/z-universal/strict-trial
for p in 0 1 2; do
  python3.10 probe.py --raw --lo "$p" --hi "$p" --exact || break
done
python3.10 probe_check.py "$d/probe-1-1-raw-exact.json" "$d/probe-2-2-raw-exact.json"
python3.10 probe.py --raw --lo 1 --hi 12 --root 333 --exact
```

The following commands only estimate costs. They write the number of sampled levels separately for every root.

```sh
for p in 3 4 5 6 7; do
  python3.10 probe.py --raw --lo "$p" --hi "$p" --root 3336 --width 512 --repeat 5
done
python3.10 probe.py --raw --whole --lo 1 --hi 12 --width 384 --repeat 4
```

