# Replaying the 57-vertex face rows

Run the following from the project root using Python with NumPy, SciPy, SymPy, NetworkX and python-flint. Give the replay a new work directory. Use `mixed` for a common pentagon edge and an additional point contact, `separated` for three point contacts, and `empty` for two vertices outside all pentagons. The archive of closed cases is checked separately.

```sh
python3 research/pp57_exhaust/rows/replay.py separated /tmp/pp57-sep-replay --workers 4
python3 research/pp57_exhaust/rows/replay.py separated output/pp57-exhaust/rows/separated --audit-only
```

The three stages are the angular marked-word census, mutual full-face corona consistency, and complete pentagon interval charts followed by a second corona test. Each three-stage receipt hashes compact JSON with the ordered stations and tiles. The production tables are `output/pp57-exhaust/rows/{mixed,separated,empty}/pentagons.gz`. The independent site audit is run with

```sh
python3 research/pp57_exhaust/rows/separated_audit.py output/pp57-exhaust/rows/separated/pentagons.gz
```

## Coverage

Pentagon multiplicities zero, one, two, three have minimum positive curvature 30, 12, 24, 36 degrees, respectively, with other possible values separated by 30 degrees. The excess over 57 times 12 degrees is 36 degrees. It can therefore come only from three doubles, a triple and a double, or two uncovered vertices. A triple would have degree three and every incident edge would join two pentagons. Its three distinct neighbors would all need at least two pentagons, which excludes that case. With three doubles, an adjacent pair of pentagons in a link accounts for two double vertices as endpoints of their common edge. Its remaining point contact is allowed to be on either, or neither, of those pentagons. Two common edges cannot share an endpoint without three pentagons there.

In the two-uncovered case the other 55 vertices all have one pentagon and defect 12 degrees. The uncovered stars have sum 330 degrees. They are generated independently from all words with degree three to five, including square angles and the complete residual Z census wherever a Z occurs. In each case all allowed vertex stars are available on the exterior of a pentagon's first corona, except around a pentagon already containing the three double vertices. A physical vertex in the interior of this corona cannot recur on its exterior rim because the intersection of each first-neighborhood facet with the root pentagon is a face of each.

At the three-contact stratum the two separated triangle words with all three corners exceptional survive. After splitting, each becomes a hexagon, alternating three physical sides on three pentagons with three formal sides. Contracting the pentagons leaves a triangular face with three doubled sectors. The independent audit preserves the original side labels through the split and calculates the permitted partial edge projections for every face. It also computes the endpoint transition graph of every possible strip, then recovers the production cyclic pentagon-site list by testing all assignments of a sector as a true face or as a digon.

## Supplemental chart registration

To compute the optional stronger tables from a production case, register Z and P against one another at the fresh vertex bound. The exposed rim of a Z corona is allowed unrestricted identifications of boundary vertices; all visible angular stations and their crease intervals still have to agree.

```sh
src="$PWD/research/pp57_exhaust/rows"
work="$PWD/output/pp57-exhaust/rows/separated"
archive="$PWD/output"
python3 "$src/zcharts.py" separated joint "$archive" "$work/pentagons.gz" "$work" --workers 4
bash research/pp58_exhaust/rows/refine.sh separated "$src" "$work" "$archive" "$(command -v python3)" 4
```

The optional output is `mutual.gz`. The host-input receipts cover `pentagons.gz`.
