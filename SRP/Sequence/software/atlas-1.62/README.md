# Atlas data and checks

Open the [SRP Atlas](../../output/atlas-1.62/SRP%20Atlas.html) locally in a browser. The page embeds the catalogue, viewer, and Three.js with its MIT notice. Network access is optional for following references.

This copy preserves the display identifiers of Atlas 1.62 and the original page hash in [summary.json](../../output/atlas-1.62/summary.json). The page labels its source run “Sequence 1.0” and records 8,954 decisions. The deposited run has **one additional EMPTY map**, `5FDE5397`. Both runs have the same 353 realized maps and 1,446 proper classes. Of these, 18 belong to the two infinite families. The remaining 335 maps contribute 1,428 proper classes.

The [identifier table](../../output/atlas-1.62/identifiers.csv) links each displayed ID to the deposited run by `candidate_id` and `swift_id`. The `case` and `coordinate_id` columns refer to this run only. For example, J85 is `4.[68].1` in the Atlas and `4FDE176-1` in the coordinate export.

## Reconciliation

Run the commands from the repository root. The following checks use only the Python standard library.

```sh
python3 -B software/atlas-1.62/check_atlas.py --swift-only
python3 -B software/atlas-1.62/check_atlas.py
```

The first command checks the Atlas digest, the EMPTY and COMPLETE sets, map labels, face digests, vertex configurations, multiplicities, the order by interior count, and every stored Swift witness against `results.zip`. The second also checks the exact coordinate tables, including frames, constants and labelled vertices. Use `--coordinates PATH` for a regenerated `coordinates.json`. Use `--write-ids PATH` to regenerate the identifier table.

## Geometry and volumes

The [volume table](../../output/swift-coordinates/all-002/volumes.json) contains an expression, a rounded decimal and MathML for every stored realization. Its keys are the `coordinate_id` values in the identifier table. The symbols refer to the shared constants of the corresponding [coordinate table](../../output/swift-coordinates/all-002/coordinates.json).

With the project dependencies installed, run the following checks independently.

```sh
python3 -B software/atlas-1.62/check_atlas.py --mirrors --cuts '11.[1].1'
python3 -B software/atlas-1.62/volumes_run.py --atlas-id '4.[68].1'
python3 -B software/atlas-1.62/volumes_run.py --workers 4
python3 -B software/atlas-1.62/check_atlas.py --volumes tmp/atlas-1.62/volumes.json
```

The mirror and cut options repeat the numerical geometry tests in [srp-coordinates](../srp-coordinates/). `atlas_mirrors.py` checks 252 mirror pairs. `srp_cuts.py`, `cap_tilings.py` and `srp_piece_match.py` construct planar cuts, tile their interfaces and identify the capped pieces. Use `--cuts all` to include all 2,713 cuts of the finite catalogue plus the three equators of the octahedron (`antiprism-3`). Further checks of the classification and symmetries are in [research](../../research/README.md).

The single-volume command evaluates the exact embedded table for J85. It gives `((2*b + 1)*(q + 1) - 2)/(6*c)`, approximately 3.6012220097339303125. The batch command uses the deposited Coordinates export, writes a fresh table under `tmp/`, and accepts `--source PATH` and `--out PATH`. The final command compares all 1,446 rounded volumes with the Atlas.

Small regression tests run from the module directory.

```sh
(cd software/srp-coordinates && python3 -B -m unittest test_atlas_mirrors test_srp_cuts test_cap_tilings test_vertex_configuration)
```

## Scope

The HTML is the original, self-contained viewer. This directory contains the scripts used to check the mathematical data. Presentation-only build steps are omitted. For portability, the volume driver defaults to the deposited run and supports a single Atlas ID. The shared volume and vertex-configuration modules omit obsolete viewer entry points. Their mathematical routines are unchanged.
