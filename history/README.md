# Historical research on parquet polyhedra

This private research snapshot preserves 4,324 original files. It follows the development of the classification from individual belt searches to angular bases, cores and their openings. The [source index](index.tsv) covers every file, including the contents of the three ZIPs.

## Reading the archive

| Location | Files | Contents |
|---|---:|---|
| [research/](research/) | 1,476 | Manuscripts, supporting lemmas, programs, tests and exploratory notes |
| [output/parquet-atlas-tables/verify.py](output/parquet-atlas-tables/verify.py) | 1 | The historical table consistency check |
| [Pass B explorations](explorations/pass-B-explorations.zip) | 520 | Belts, core searches and openings, including Q9, Q25 and Q27 |
| [Pass Z explorations](explorations/pass-Z-explorations.zip) | 1,723 | Earlier collar searches and investigations on the reduced alphabet |
| [Vertex census experiments](explorations/vertex-census-experiments.zip) | 604 | Searches by vertex count and the pentagon-free Z pilot |

For the later methods, begin with the [B construction](research/b_universal/README.md) and [five-word enumeration](research/z_universal/README.md). The original source tree includes all 384 LaTeX documents and 63 Markdown files as individual files.

These are historical versions. Intermediate conjectures, counts and reports can predate corrections. The design for a separate proof distribution requires a clean run without these files. Several **current historical programs still need extracted files**. For example, [wheels.py](research/b_universal/wheels.py) imports two archived B modules, and [maps.cpp](research/z_universal/maps.cpp) includes two archived headers from the vertex census.

## Integrity and provenance

- [index.tsv](index.tsv) records the path of each ZIP relative to this directory. An empty archive field identifies an individual file here. In both cases the member field gives the original relative path. The byte count and SHA-256 cover the uncompressed original. The last two columns give preliminary review notes and proposed destinations. They describe possible reuse, rather than a running dependency graph.
- [provenance.tsv](provenance.tsv) identifies 4,139 historical output records by their original relative paths, byte counts and SHA-256 digests. These references include comparisons and candidates for later verification. Listing a digest does not imply that the data file is deposited here.
- [worker-inputs.tsv](worker-inputs.tsv) records 39 historical input fingerprints across the four worker variants. Paths describe the original builds.
- [SHA256SUMS](explorations/SHA256SUMS) identifies the three ZIP files themselves. Their timestamps were normalized for reproducibility.

## Inspecting a complete source snapshot

From the repository root, check the three archive digests, copy the individual sources into an empty temporary directory and restore the disjoint ZIP members there.

```sh
set -e
(cd history/explorations && shasum -a 256 -c SHA256SUMS)
work=$(mktemp -d)
cp -R history/research history/output "$work/"
for archive in history/explorations/*.zip
do
    unzip -nq "$archive" -d "$work"
done
printf '%s\n' "$work"
```

The following read-only check in the same shell validates every restored file against the source index.

```sh
python3 - "$work" <<'PY'
import csv
import hashlib
import sys
from pathlib import Path

root = Path(sys.argv[1])
seen = set()
with Path("history/index.tsv").open(encoding="utf-8", newline="") as stream:
    for row in csv.DictReader(stream, delimiter="\t"):
        key = row["member"]
        data = (root / key).read_bytes()
        if key in seen or len(data) != int(row["bytes"]) or hashlib.sha256(data).hexdigest() != row["sha256"]:
            raise SystemExit(f"Mismatch at {key}")
        seen.add(key)
if len(seen) != 4324:
    raise SystemExit("Incomplete source index")
print(f"Verified {len(seen)} files")
PY
```

## Before reuse or public distribution

Restoring the sources alone does not supply every external dependency, run environment, intermediate data file or previous machine configuration. Treat old launch, monitor, synchronization and cleanup scripts as historical records. They can contain original workstation paths, host names and server addresses. Review these settings before running any code. Before making this snapshot public, review machine metadata, attributions and redistribution rights, including third-party material in the archives. Any redacted edition needs its own checksums and source index.
