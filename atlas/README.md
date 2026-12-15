# Parquet Atlas

The [classification page](https://alex271828-arch.github.io/parquet-polyhedra/classification.html) lists four infinite families and thirteen finite construction families. Start there to choose a family or filter by face words. The [home page](https://alex271828-arch.github.io/parquet-polyhedra/) opens the decorated dodecahedra.

## Get the version used for the proof comparison

The [public repository](https://github.com/alex271828-arch/parquet-polyhedra) holds the site and publishes it on GitHub Pages. This project records a commit at `atlas/site`. The proof and its verifier work without this optional submodule.

From the repository root, run the following after cloning or switching revisions. A GitHub ZIP of the private project omits submodule contents.

```sh
git submodule update --init -- atlas/site
git submodule status -- atlas/site
```

The status line shows the checked-out public commit. A leading `+` means it differs from the recorded revision.

## Run locally

After initializing the submodule, start a static server with Python 3.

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

## Maintaining the Atlas

Make and publish all site changes in the public repository. GitHub Pages follows its `main` branch. Updating the live site leaves the proof comparison reproducible at the previously pinned commit.

To adopt a new public revision for comparison, fetch it in `atlas/site`, check out the reviewed commit there, and run the checks above. Also [compare the combined census](../release/README.md#comparing-a-fresh-census-with-the-deposit) when available. In this repository stage `git add atlas/site` and commit the revised pointer. Never copy website files into the private repository.

The [initial public edition](https://github.com/alex271828-arch/parquet-polyhedra/tree/5d64ce54735cbe14fd768bc93c35cd972468dcd0) preserves all 623 site files from the original Atlas revision `c0bf2025ebaae2f1246d9c7447f360350be8aa16`. Regeneration from a fresh enumeration remains a separate task.

The bundled DM Sans font is distributed under the [SIL Open Font License 1.1](https://github.com/alex271828-arch/parquet-polyhedra/blob/main/DM-Sans-LICENSE.txt).
