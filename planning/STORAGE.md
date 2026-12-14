# Parquet Atlas storage estimate

The planned distribution fits comfortably in ordinary Git and GitHub Releases. All figures use decimal MB. Measurements use the local source files available on 14 December 2026. These are planning measurements for a first revision. No additional files were uploaded.

## What is in history/research?

This directory preserves selected source files from the research workspace. Most are earlier explorations. Some are original versions of algorithms to be consolidated into the new proof. Every archived source must be reviewed before deposit. The finished proof must run with the entire history directory removed.

| Original names | Subject | Files | MB |
|---|---|---:|---:|
| `parquet_small_z_*` | Reduced-alphabet Z cases | 1,467 | 6.86 |
| `parquet_z_*` | Earlier Z cases | 307 | 1.72 |
| `parquet_sixty_*` | B belts and core searches | 578 | 3.76 |
| `b_universal/` | B reduction and reconstruction | 84 | 0.47 |
| `z_universal/` | Five-word enumeration and supporting lemmas | 432 | 2.30 |
| `z_core_pilot/` | Pentagon-free Z pilot | 49 | 0.23 |
| `pp*/` | Vertex-count experiments and searches | 619 | 2.57 |
| `Other files` | Other passes, geometry, Atlas development and notes | 787 | 5.80 |
| **Total** | | **4,323** | **23.70** |

There are 3,372 Python files, 384 LaTeX sources and 567 other files, including C++ code, headers, notes and site checks. In the reduced Z group, 401 file names start with `parquet_small_z_4455_` and 247 with `parquet_small_z_3355_`. The B group includes 156 files starting with `parquet_sixty_q27_`. These are file counts, independent of the numbers of mathematical cases or final proof programs.

One more archived file, `history/output/parquet-atlas-tables/verify.py`, brings the full source inventory to 4,324. The proposed index, provenance, worker fingerprints, archive guide and comparison program live separately at the root of `history/`. See the [individual source paths and checksums](history.tsv).

The original layout would put 3,134 files and 14 directories directly in `history/research/`. GitHub [recommends 3,000 entries or fewer per directory](https://docs.github.com/en/repositories/creating-and-managing-repositories/repository-limits). One option is to group the 1,467 `parquet_small_z_*` files under a dedicated directory and retain the original path in the archive index. An alternative is to offer the historical tree as an archive preserving the paths needed by old imports.

## Measured storage

The trial used an isolated local Git object store with the current Atlas at `c0bf202`, the archived originals, the present-day sources for the proposed proof and manuscript, available result files, a README and sample indexes. Git packed file trees without importing the history of any previous repository. The table reports file bytes before compression, then bytes in a Git pack. Exact duplicates across groups are shared when packed together. The original research sources serve as size estimates for the future rewrite.

| Group or alternative | File MB | Packed MB |
|---|---:|---:|
| All 4,324 archived originals | 23.71 | 9.23 |
| Complete current Atlas including data and assets | 40.03 | 17.94 |
| Proof source material before consolidation | 2.19 | 0.79 |
| Manuscript source material | 1.37 | 0.57 |
| README and example indexes | 1.43 | 0.27 |
| 22 of 82 planned results with existing counterparts | 51.09 | 46.58 |
| Combined trial excluding evidence | 119.83 | 74.05 |
| Same trial with the large decagon file moved to Releases | 80.46 | 34.67 |
| 81 of 226 planned evidence files with existing counterparts | 11.08 | 9.53 |
| Combined trial if the available evidence were also committed | 130.90 | 83.47 |

## Space to allow for completion

Allow **100–150 MB in Git** for the first complete version with compact results, including room for new code, tables, illustrations and indexes. The measured baseline is 74 MB. The extra allowance is a planning choice, not an upper bound. The 39.37 MB compressed decagon stream alone adds about 39 MB per full replacement if Git cannot delta-compress it. Keeping it in the release with a recorded digest would leave a 35 MB baseline. Avoid committing repeated generated archives, checkpoints or per-node logs. The project’s existing local search output and scratch directories contain roughly 5.6 GB including abandoned runs.

For **one release** allow roughly **0.25–0.6 GB** of attachments, with 1 GB as a comfortable planning reserve. This counts the separately downloadable results and Atlas even if equivalent data is tracked in Git. The following are estimates for future products.

* Complete results may need about 70–90 MB. The current partial results archive is 46.6 MB. The projection adds 1–4 KiB per B core or paired descriptor, 32 bytes per Boolean block and 128 bytes per explicit map for additional addressing, plus smaller tables. The input counts are 6,373 ordinary cores, 173 paired bases, 65,063 Boolean blocks and 67,103 explicit non-B maps.
* Evidence may take roughly 125–420 MB. The present partial archive is 10.1 MB. Allow 1–4 KiB compressed per explicit map for witnesses, 32 bytes for each of 540,007 decagon markings, and about 30–100 MB for further coverage, interval, orbit and family records. The estimate assumes reproducible replay for large searches. Full recorded search trees could cost much more.
* The Atlas download measures 17.8 MB. Allow another 20–60 MB for the proof package and two illustrated PDFs. Keep the 53 million types described by construction families in their compact form wherever the proof permits.

## Capacity checks

The [GitHub large-file guidance](https://docs.github.com/en/repositories/working-with-files/managing-large-files/about-large-files-on-github) gives an ideal repository size under 1 GB. Ordinary Git warns above 50 MiB per file and blocks files above 100 MiB. The largest planned existing file is 37.54 MiB. [GitHub Releases](https://docs.github.com/en/repositories/releasing-projects-on-github/about-releases) permits up to 1,000 assets per release, each under 2 GiB, with no stated aggregate release size or bandwidth cap. Recheck individual sizes when producing the first release and split very large evidence volumes if necessary.

The [500 MB allowance on GitHub Free](https://docs.github.com/en/get-started/learning-about-github/githubs-plans) is for GitHub Packages. This distribution does not require Packages or Git LFS. Repository storage is separate from hosted compute and build artifacts. If the Atlas is later published on [GitHub Pages](https://docs.github.com/en/pages/getting-started-with-github-pages/github-pages-limits), the 40 MB site fits the 1 GB size limit. Pages availability for private repositories depends on the plan.
