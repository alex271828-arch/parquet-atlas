# B without protected faces, one-dimensional signed length space

This is a bounded experiment. It does not certify exhaustion. The six words
are T, R, A, Z, B and H. Vertex words have positive defect and angles 60,
90 and 120 degrees. The root is B, starting at the unique acute corner.
An unfixed edge pairs with a free dart or meets a new vertex. Face paths
are recognized by exterior turns and the rule that only rectangles have
right angles. Disk budgets and dyadic link arithmetic follow pass Z.

Two necessary conditions are specific to a one-dimensional length space.

* There are at most four more vertices of degree three than of degree
  five. Spatial cancellation gives three dependencies among the closure
  equations, so nullity is at least E - 2F + 3 = (v3 - v5)/2 - 1.
* No facet has all vertices trivalent. Its plane could be moved separately.
  Such a variation could be scaling only for a pyramid, where the other
  planes meet at one point. All lateral triangles are equilateral, and B
  cannot close with equal sides.

Reproduce the pilot from the project root.

```sh
D=tmp/b-universal/anchorless
R=research/b_universal/anchorless
python3.10 -B "$R/build.py"
"$D/search" 3000000 > "$D/bounded"
python3.10 -B "$R/check.py" < "$D/bounded" > "$D/rays"
c++ -std=c++20 -O3 research/z_universal/strict/growth/link_boxes.cpp -o "$D/links"
python3.10 -B "$R/links.py" < "$D/rays" > "$D/fans"
"$D/links" < "$D/fans" > "$D/verdicts"
python3.10 -B "$R/verify.py" "$D/verdicts" < "$D/fans"
```

At 3,000,000 visits the worker was partway through its 171st oriented
root. The 2,114 emitted maps had nullities 0, 1, 2 and 3 with counts
37, 852, 1,124 and 101. After exact elimination and positivity testing
the 24 distinct positive rays up to reflection all had exact flat witnesses.
The last step checks proposed rational scaled Gram coordinates, reporting
failed guesses as unknown. Exclusion of flat witnesses uses weak-link
uniqueness as in pass Z. Passing 0 removes the visit cap. No uncapped
run has been completed.
