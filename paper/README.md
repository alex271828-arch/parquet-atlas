# Parquet Polyhedra

**Serge Ferleger** · 17 December 2026 · [Read the paper (PDF)](parquet-polyhedra.pdf) · [AMS-LaTeX source](parquet-polyhedra.tex)

Chapters 1–6 introduce the problem and describe the construction families. Chapters 7–14 prove the classification. Chapters 15 and 16 treat regular faces, conditional edges and the [Atlas of Parquet Polyhedra](https://alex271828-arch.github.io/parquet-polyhedra/classification.html). Appendix B explains how to run the [proof package at the revision cited in the paper](https://github.com/alex271828-arch/parquet-atlas/tree/3c8cfe5a75a317bdca0686c03e8f22615c0e5172/proof).

The source includes the illustrations, tables and bibliography. To build the PDF, run the following command in this directory with Tectonic installed.

```sh
tectonic -X compile parquet-polyhedra.tex
```

The [earlier outline](parquet-paper-plan.pdf) records the original plan. The chapter numbering in the manuscript supersedes it.

## Computational guide

The [41-page guide](parquet-enumeration-guide.pdf) collects the [reconciliation](../proof/census.tex), [early constructions](../proof/early.tex), [large constant faces](../proof/large.tex), [pass B](../proof/pass-b.tex) and [five-word search](../proof/lemmas.tex). The five articles keep their original page numbers. Use the contents links or PDF bookmarks to switch articles.

Each note can be typeset separately. For the combined edition install Tectonic, NumPy, ReportLab and pypdf 6. From the repository root run `git submodule update --init -- atlas/site` and then `python3 paper/guide.py new-guide.pdf`. The [cover](cover.tex) shows an F prism drawn from the Atlas. Only the optional typesetting script uses these data. The enumeration and its verifier run without them.

## Main references

| Reading order | Typeset document | AMS-LaTeX source |
|---|---|---|
| 1 | [The construction families and counts](parquet-atlas-classification.pdf) | [Classification](../history/research/parquet-atlas-classification.tex) |
| 2 | [Realizations of a type](parquet-representative-cones.pdf) | [Realization cones](../history/research/parquet_representative_cones.tex) |
| 3 | [Atlas parameters](parquet-atlas-moduli.pdf) | [Moduli](../history/research/parquet_atlas_moduli.tex) |
| 4 | [Pass B in three stages](three-stages.pdf) | [Main text](../history/research/b_universal/stages/three-stages.tex) and [support lemma](../history/research/b_universal/stages/support.tex) |
| 5 | [Detailed argument for B](pass-b-enumeration.pdf) | [Enumeration](../history/research/b_universal/pass-b-enumeration.tex) |
| 6 | [The joint five-word census](angular-complete.pdf) | [Angular census](../history/research/z_universal/angular-complete.tex) |

The [B proof diagram](pass-b-proof-graph.pdf) has a [drawing program](../history/research/b_universal/proof_graph.py). The [earlier Z proof](pass-z-enumeration.pdf) and [its source](../history/research/z_universal/strict/growth/sources/pass-z-enumeration.tex) document the separate Z search. The joint five-word account explains the later organization. The two approaches count overlapping objects, so their totals should never be added.

The [outline source](../history/research/parquet-paper-plan.tex) and underlying research notes are retained in the historical tree. Older notes can describe superseded stages and refer to files in the original workspace.
