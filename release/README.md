# Deposit record

[manifest.tsv](manifest.tsv) lists each tracked payload with its byte count and SHA-256 digest, excluding the manifest itself. [coverage.tsv](coverage.tsv) compares this snapshot against the design, including work still to be written. [The source index](../history/index.tsv) separately identifies each historical source, including individual ZIP members.

The 81 supporting records currently available occupy about 11 MB. They are tracked alongside the 22 result files so the checker works immediately after checkout. There is no need to recover an earlier build directory.

## Export just the portable records

From a Git checkout, use the command below or the optional shortcut `make package`. It exports the committed files without any Git metadata.

```sh
git archive --format=zip --prefix=parquet-records/ --output=parquet-records-portable.zip HEAD proof results evidence
```

After extracting the ZIP, open the directory containing `proof`, `results` and `evidence`. See the [checker instructions](../proof/README.md). Git, Make and Node.js are unnecessary to check the extracted files.

## Portability checks on this snapshot

All 115 packaged files were extracted to a different directory with spaces and non-ASCII characters. Their bytes were checked against the checkout. Files and subdirectories were made read-only. From a separate working directory, isolated Python 3.10, 3.12 and 3.14 on macOS produced identical successful outcomes with an empty executable search path. No Atlas, historical tree or previous search directory was present in the exported package. An altered CSV in a disposable copy triggered rejection. The results-only check also passed with the evidence directory removed.

Text and decompressed record contents were scanned for local installation paths, machine identifiers and server addresses. Relative provenance strings in the inventories are informational. The test does not claim execution on other operating systems.

## Before an independent proof release

Run each future enumeration stage from clean declared inputs. Require repository-relative paths, portable formats, declared compiler and library requirements, configurable worker counts, and explicit failures for unsupported environments. Repeat the run from a moved directory with prior results, the Atlas and historical sources inaccessible. Compare normalized outputs on more than one operating system and processor architecture. Record measured resources and all unresolved cases before designating an exhaustive release.
