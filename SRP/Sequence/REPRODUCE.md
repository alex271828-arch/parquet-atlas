# Reproducing the classification

Run these examples from the root after [setup](README.md). Each example uses a fresh output directory. The checks read the reference data under `output/`. New computations write under `work/`. Do not enable Python optimization.

## Replay a single stored decision

```sh
python -B tools/records.py extract work/one --case 4FDE176
u=software/universal-swift/universal-swift
"$u" work/one/inputs/4FDE176.json --replay work/one/results/4FDE176.json
software/swift-coordinates/swift-coordinates work/one --id 4FDE176-1
python -B software/atlas-1.62/volumes_run.py --atlas-id '4.[68].1'
```

This is J85. The [identifier table](output/atlas-1.62/identifiers.csv) supplies the correspondence. Use `--case` repeatedly or select a pass, for example `--pass 7`. The commands below exercise all four seed counts, both one-seed methods and an EMPTY case.

```sh
python -B tools/records.py extract work/sample --case 3FDE3 --case 6FDE31 \
  --case 4FDE37 --case 4FDE67 --case 3FDE11 --case 5FDE5397
software/universal-swift/universal-swift work/sample/inputs --jobs 3 --replay work/sample/results
```

## Audit the stored coordinates

```sh
python -B tools/records.py extract work/reference --with-coordinates
python -B software/swift-coordinates/audit.py work/reference work/reference/coordinates
cmp work/reference/coordinates/audit.json output/swift-coordinates/all-002/audit.json
```

The extractor restores the 8,955 input rows, the corresponding decisions and the individual tables from the combined export. The independent 384-bit audit checks 74,221 unit edges, 563,244 labelled pairs and 1,446 orientations. The formulas for 1,439 realizations are explicit. Seven use jointly isolated real solutions. The [summary](output/swift-coordinates/all-002/summary.json) lists their IDs.

To regenerate the coordinates from the extracted decisions, use a new destination.

```sh
software/swift-coordinates/swift-coordinates work/reference --jobs 8 --out work/regenerated
python -B software/swift-coordinates/audit.py work/reference work/regenerated
python -B software/atlas-1.62/check_atlas.py --coordinates work/regenerated/coordinates.json
```

The last command tests exact agreement with the archived presentation, including the frame and the choice of constants. A different presentation can describe the same geometry.

## Repeat the full calculation

The two initial stages can take many hours and require substantial disk space. Choose the worker count for the host. The [Filter wrapper](software/sequence-1.1/README.md) defaults to the local machine. Each command below assumes successful completion of its predecessor.

```sh
software/census-2.0/census all --plan
software/census-2.0/census all --output work/census --workers 8 --deep
software/sequence-1.1/filter-all --input work/census --output work/filter --workers 8
python -B tools/records.py extract work/new --filter work/filter --inputs-only
software/universal-swift/universal-swift work/new/inputs --jobs 8 --out work/new/results
software/swift-coordinates/swift-coordinates work/new --jobs 8 --out work/coords
python -B software/swift-coordinates/audit.py work/new work/coords
```

For a new solve starting from the archived FDE lists, skip Census and Filter and omit `--filter work/filter` from the extraction command. Only COMPLETE and EMPTY settle a map. A missing result, OPEN or an error leaves a gap. Keep the Census and Filter journals for a later replay of exclusions. The [single-pass Filter guide](software/filter-2.1/README.md) describes that replay.

To repeat every Swift decision without writing new solver records, first extract `work/reference` as above, then run

```sh
software/universal-swift/universal-swift work/reference/inputs --jobs 8 --replay work/reference/results
```

## Additional calculations

- [Atlas calculations](software/atlas-1.62/README.md) cover volumes, mirrors, vertex configurations, planar cuts and the identification of both pieces.
- [Mathematical checks](research/README.md) cover the local lemmas, the catalogue, symmetries, degrees, signatures, variance and four-dimensional examples.
- [Paper index](SCRIPT_INDEX.md) identifies the entry points, imported modules and native kernels used in each section.

Run the regression tests with the same environment.

```sh
python -B -m unittest discover -s software/census-2.0/tests
python -B -m unittest discover -s software/filter-2.1/tests
python -B -m unittest discover -s software/universal-swift
python -B -m unittest discover -s software/swift-coordinates
python -B -m unittest discover -s software/srp-coordinates
```
