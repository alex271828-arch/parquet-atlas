# Signed cone test for sources

[Proof](criterion.tex) · [Exact test](criterion.py)

Call `classify(faces)` on a realizable map in the project format. It accepts the five face words T, R, A, Z and P and assumes Z is present. The output is `reducible` or one of four source certificates. Positive pentagon side lengths are free to vary. The test is global and presupposes a convex realization.

Run this control from the project root with Python 3.10, python-flint and NetworkX.

```sh
python3.10 research/z_universal/strict/growth/sources/cone/criterion.py --workers 4
```

The driver reads the old catalogue for input and compares the computed source IDs against the separate contraction forest after classification. All 6,202 decisions agree, with 5,960 reducible maps and 242 sources.

| Source certificate | Count |
|---|---:|
| Pentagon sides generate the coordinate cone | 236 |
| Two parallel pentagons and one transverse coordinate | 2 |
| No pentagons and one-dimensional length space | 2 |
| No pentagons and two flat boundary rays | 2 |

A complete census still requires an independent generation of the sources.

[Rank lemma for partial maps](rank.tex). If a completion with exactly two disjoint pentagons remains possible, safely retain one extra null direction or run that subfamily separately without rank pruning.

# Reusing exact fold witnesses

[FoldCache](fold_cache.py) learns a list of exact scaled fold values for each algebraic field encountered in a worker. [StarCache](star_cache.py) additionally records each cyclic link and all its rotations and reflections. Both start empty. Every successful proposal is checked afresh by `pentagon_links.verify` on the full map. A cache miss, a failed numerical solve or an unsuccessful verification cannot exclude a map.

Instantiate `cache = StarCache()` once per worker. On each positive map try `cache.predict(fans, len(pairs))`. A result is the verified pair `(cert, flat_edges)`. If the result is `None`, run the usual interval test. On surviving rows of `finish12.boxes`, call `cache.solve(fans, list(map(float, line[4:])))`. If this fails to find a certificate, retain the map as unresolved.

The single-process benchmark can be repeated while the scratch samples are present.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3.10 research/z_universal/strict/growth/sources/cone/bench_folds.py tmp/z-universal/irreducible
```

The local sample comprised 100 maps at \(d=0\) and 46 at \(d=2\). The reference interval test took 7.34 s including compilation, excluding six maps. Both cache strategies agreed on every verdict, including 139 weak solutions with flat edges and one strict solution. Starting empty, the link table proposed 137 verified witnesses before consulting any interval row for those maps. The remaining three witnesses took two fresh solves and one transfer. Rechecking the 146 maps with the populated link table took 0.44 s, excluding the interval fallback for the six misses. These timings measure a small sample with many repeated links.
