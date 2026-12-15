# Classification snapshot

These 22 files are outputs of the existing computations. The [fresh enumeration](../proof/README.md) writes its own outputs to a separate directory. The [inventory](inventory.tsv) records the original project paths, byte lengths and SHA-256 hashes. An inventory path is relative to this directory.

Run `python3 proof/check.py` at the repository root with Python 3.10 or newer. Only the standard library is required. This checks the snapshot's integrity and internal consistency. A successful check does not establish geometric realizability or exhaustive coverage of possible polyhedra.

| Directory | Content |
|---|---|
| [tables](tables/) | 13 families, 28 passes and 232 subdivisions. The finite count excludes the four standard infinite families and identifies mirror images. |
| [17-B](17-B/) | 898 contributing angular bases. The 725 ordinary bases yield 6,373 cores and 30,335,900 types. Another 173 bases with adjacent decagons give 22,916,715 types through the paired construction. The two branches are distinguished by the `kind` column. |
| [21-C10](21-C10/) | The first JSON line is a header. Each subsequent line records a finite map, a family and its belt multiplicities. The 49,235 keys count unmarked types. |
| [22-C8](22-C8/) and [23-C6](23-C6/) | The octagon and hexagon streams retain four standards each. Remove entries marked by `standard_family` and `standard`, respectively, to recover the 117 and 11,245 finite types. |
| [five](five/) | All five terminal words together, including six standards. The full file has 6,325 maps. Matching the finite map index leaves 6,202 with Z, 70 with C5 first, 13 with A first, 27 with C4 first and seven with C3 first. |

Base, core and type indices are local to their own tables and start at zero. In the dart arrays a triple `[k, n, t]` records the corner angle in units of π as `(k−2)/k`, the next dart on the face and the opposite dart. The stored identifier hashes the Python representation of a tuple of integer triples. The checker uses the supplied ordering. It does not independently minimize over all roots and both orientations.

The checker verifies row and column sums, grouped subdivisions, ordinary core counts, map identifiers and the correspondence of the B and five-word tables. For C8 and C6 it reads the stored IDs. For B, the five-word maps and C10 it recomputes IDs from darts. The early passes and C20, C16 and C12 are represented by the available tables rather than a full collection of individual map streams. The 53 million B types are represented by families and counts.
