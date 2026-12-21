# PFan Atlas · 4,958 cores

[Explore PFan Atlas](https://alex271828-arch.github.io/parquet-polyhedra/pfans/) · [Read the paper](https://github.com/alex271828-arch/parquet-atlas/blob/main/normal-fans/paper/paper.pdf) · [Computer proofs](../proofs/) · [PP Atlas](https://alex271828-arch.github.io/parquet-polyhedra/classification.html)

The Atlas displays **141 maximal fans, 4,958 cores and 53,319,718 PP types**. The four infinite series lie outside this catalogue. Reflections count as equivalent. Each type belongs to one core and may occur on several maximal fans.

To use the Atlas offline, download the repository, extract the archive and open [site/index.html](site/index.html) in a current browser. Keep the files inside `site/` together. The catalogue and both geometric views work locally. Following a link to the PP Atlas requires a network connection.

## Try the generators

Open [M022, core 958](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M022/C958/1/assembly/1.2.4). Toggle sites 0 and 1 separately, then together. Their diagonals cross at a fourfold node on the sphere. The corresponding face of the solid is a rectangle. Site 2 bevels a pair of pentagons. Sites 3 and 4 are openings. The five independent choices give 32 PP types. The initial selection {0, 1, 2} gives PP 686277, numbered 10.1495 in the PP Atlas.

- **Operations → Examples** illustrates the different kinds of site. **All 4,958 cores** opens each core on a maximal fan where all its sites can be used together. On a different fan only some sites may be available.
- **Browse** groups maximal fans by construction or symmetry. **Dominoes** compares 78 fans in ten groups. **All 141** lets you filter by indecomposability, largest facet or availability of nonempty generators.
- **Maximal fan**, **Bare core** and **PP type** switch between wall systems. Drag either view to rotate both. If the bare core has no positive realization, its spherical map remains visible.
- **Find type or core** accepts a core number, PP number, PP Atlas reference or link. Try `C958`, `old C2242`, `old B47`, `PP 56` or `3.48`. The last two identify [the same type](https://alex271828-arch.github.io/parquet-polyhedra/pfans/#M131/C37/1/assembly/3.6). The share button preserves the fan, core, placement, viewing stage and selected generators.

## Cores and sites

Core numbers C1 through C4958 follow the [ordered basis](../proofs/example/basis.json.gz) of the paper. A site restores specified walls, for example the five spokes of a pentagonal truncation. A generator is a set of sites. Selecting several generators takes their union, so repetitions and order have no effect. Symmetries of the core identify equivalent unions.

Of the 46,071 generators, 41,544 are nonempty. The remaining 4,527 are empty generators, one for each core that is itself realizable as a PP. These counts include each core once, regardless of how many times it occurs in the Atlas.

| Operation | Cores with at least one such site |
| --- | ---: |
| Opening with 72° apex angles | 3,696 |
| Opening with 90° apex angles | 71 |
| Square diagonal | 181 |
| Decagonal bevel | 173 |
| Octagonal bevel | 14 |
| Paired pentagons | 711 |
| Triangular truncation | 3 |
| Pentagonal truncation | 9 |

The rows overlap. There are 3,198 cores with openings alone, 200 with bevels alone, 12 with truncations alone, 698 with mixed operations and 850 fixed cores.

## Offline packages and checks

Run the commands below from the directory containing this README. Use Python 3.10 or newer with assertions enabled and Node.js 22 or newer. The Python programs use the standard library.

```sh
python3 -B build/package.py
```

This copies the static site to `dist/` and creates two portable versions in `output/`. Open `parquet-fans-4958.html` as a single file, or extract `parquet-fans-4958.zip` and open its `index.html`.

The following checks use the distributed `site/`, `build/inputs/` and [proof example](../proofs/example/). They can run directly from the repository archive.

```sh
python3 -B build/check-data.py
node build/test-reverse.cjs
node build/test-metrics-3d.js
node build/test-metrics-model.js
```

The data check compares the cores, labelled sites, generators, symmetry actions and all 10,704 fan–core incidences with the proof example. It also checks all 53,319,718 addresses and 867 distinct sets of maximal fans containing a type against the original numbering. The reverse lookup test covers 17,240 round trips across 13 PP Atlas categories. The geometry tests exercise the 11,141 placements. The browser computes the solid numerically. The [proof programs](../proofs/) derive the classification independently of the viewer and its data.

For optional browser tests, install Playwright and Chromium. Set `CHROME_PATH` to use an existing Chrome installation. Run the second command after creating the offline packages.

```sh
node build/smoke.cjs
node build/smoke.cjs "$(node -p "require('node:url').pathToFileURL('output/parquet-fans-4958.html').href")"
```

## Rebuilding the viewer data

The inputs under `build/inputs/` preserve the original PP numbering, the placement and dissection data, and the tables used to group and draw the maximal fans. The first two commands regenerate the catalogue, addresses, fan geometry and browsing tables in `site/data/`.

```sh
python3 -B build/catalogue.py
python3 -B build/maxima.py
```

Only regeneration of the PP Atlas links needs the [PP Atlas source](../../atlas/). For a Git checkout, initialize its pinned submodule once. The link builder uses the PP Atlas numbering routines and checks 98,573 links before writing `site/data/links.js`.

```sh
git submodule update --init --recursive -- ../../atlas/site
node build/links.cjs
```

For a source archive, pass the path to a separate copy of the PP Atlas site as `node build/links.cjs /path/to/site`. The distributed `links.js` already contains the cross-references. Neither opening the viewer nor running the checks above requires this extra source.
