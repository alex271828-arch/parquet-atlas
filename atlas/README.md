# Parquet Atlas

The [classification page](site/classification.html) lists four infinite families and thirteen finite construction families. Start there to choose a family or filter by face words. The [home page](site/index.html) opens the decorated dodecahedra.

## Run locally

From the repository root, start a static server with Python 3.

```sh
python3 -m http.server 8000 --bind 127.0.0.1 --directory atlas/site
```

Open [the classification](http://127.0.0.1:8000/classification.html) in a recent browser. The viewer fetches local JSON and compressed filter indexes over HTTP. Opening an HTML file directly from disk can prevent those requests. Stop the server with Ctrl+C.

## Check the distribution

From the repository root run the following with Node.js 18 or newer. No npm packages are required.

```sh
node atlas/check.mjs
```

Each finite type has one byte in its family's filter index. The byte selects a bit mask of face words. The checker counts those bytes, assigns each mask to its earliest present word and compares all 364 cells with [the family and pass table](../results/tables/pass-matrix.csv). It also checks the totals for each face word, the word order and local HTML and CSS file references.

The checks establish consistency of the distributed data. They do not test individual 3D realizations, dynamically generated links or completeness of the mathematical enumeration.

## Source and font

The 623 files in `site/` reproduce the static distribution at revision `c0bf2025ebaae2f1246d9c7447f360350be8aa16` of the original Atlas project. This is a snapshot. Regeneration from a fresh enumeration remains a separate task.

The bundled DM Sans font is distributed under the [SIL Open Font License 1.1](site/DM-Sans-LICENSE.txt).
