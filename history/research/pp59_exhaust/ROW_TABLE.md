# Reproducing the 7,499 face rows used by the 59-vertex host search

From the project root, use Python 3.10 or later with NumPy, SciPy, SymPy, NetworkX and python-flint. The production machine used python-flint 0.9.0. Give the driver a new work directory. The Z and P chart libraries locate their archived data under the project's `output/` directory.

```sh
python3 research/pp59_exhaust/z_replay7499.py /tmp/pp59-row-replay --workers 6
```

The final table is `production.gz`. The original is `output/pp59-exhaust/z-registration/z_mutual_coronas.json.gz`. The following check uses standard Python. It hashes compact JSON containing the ordered `stations` and `tiles` arrays, which makes the digest independent of gzip timestamps.

```sh
python3 research/pp59_exhaust/z_replay7499.py --verify-table \
    output/pp59-exhaust/z-registration/z_mutual_coronas.json.gz
```

Expected SHA-256 is `896d1fb1aeab7d9c49d601a52613a14979ed4cdde4eb7db2372ed6ae2d97f0b4`. To reuse the 33 saved special-pentagon rim records, add `--saved-special-rims output/pp59-exhaust/pent-rims` to the full replay.

| Stage | Oriented rows | Rows for a pentagon at the exceptional vertex |
|---|---:|---:|
| Angular row grammar | 25,195 | 6,241 |
| Special P rim geometry and full face coronas | 13,268 | 2,217 |
| Intersection with the coarse Z and P chart results | 12,918 | 1,873 |
| Whole-word metric rim at each ordinary P | 11,760 | 1,873 |
| Repeated corona consistency | 11,700 | 1,863 |
| Refined Z chart and secondary-Z registration, then a common P chart for all Z touching each P | 11,170 | 1,555 |
| Final corona consistency | 7,499 | 1,076 |

## Inputs and geometric scope

The P census is `parquet-pass-5.json`. The P chart sources are `parquet-c5-five-rims-coupled-8.json.gz` and `parquet-c5-arc-rims-6.json.gz`. The Z angular rings come from `parquet-small-z-census.json.gz`, with unresolved marks from `parquet-small-z-4455-search/pent-cap-pilot/4455.53-finish/resume-frontier.json.gz`. Z geometry uses the `parquet-small-z-{five-growth,new-second,4444-batch-frontier,4455-batch-pent-intervals-d4}.json.gz` archives and their existing project dependencies. The census bypasses for previously closed or pending maps are checked separately in `catalogue_audit.py`.

The exceptional station has the cyclic angle word `5,3,5,3`. The other 58 stations each have one pentagon and defect 12 degrees. Both kinds are available when generating the face rows. All 87 open P angular rings satisfying these conditions enter the search, including 37 with the exceptional sector. Screening the entire residual Z frontier admits 50 marks across six families. None places a Z at the exceptional vertex.

Three uses of the 60-vertex library merit explicit checks.

* The Z rim screen extends the library's 348-degree links by both cyclic readings of the exceptional station before testing any box. The complete Z collar uses the new V59 station domains. If multiple names on its exposed rim represent the exceptional vertex, their distinct visible faces must fit in one four-sector star. A distinct first-layer face has a distinct contact side or corner on the convex root polygon. Two occurrences of the same physical facet at separate contacts would also contain the segment joining them.
* A special P already contains the exceptional vertex. The outer rim of its corona can only have ordinary stars. A first-layer face touching another corner or side of the central P cannot meet the special corner again unless it contains their intervening P side, in which case it is the already recorded side face. An ordinary P has the full V59 station menu on its outer rim. The joint Z-to-P screen includes special and ordinary P charts. It registers the archived hinge parameters and the full face markings within one cell.
* The converse P-to-Z screen tests every incident Z in a common P cell, with the older 60-vertex rim option disabled. The chart routines used here enclose the hinge parameters of the given angular ring. The newer special-P chart Q932 is handled by its Q replay in the special-rim stage. The converse screen passes through any remaining Q chart conservatively. The secondary-Z test compares shared face words and outward enclosures of Gram entries across overlapping collars.

The production fixed point has 317 station identifiers. Its 7,499 rows comprise 6,587 P rows, 811 triangle rows, 66 A rows and 35 oriented Z rows. These are necessary local possibilities. The host enumeration supplies the global compatibility and the final length exclusions.
