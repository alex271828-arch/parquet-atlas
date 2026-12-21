# Computer proofs for Parquet Polyhedra and Their Normal Fans

This version uses the 4,958 cores of the PFan Atlas. The maximal-fan search and counting programs are unchanged. The second round of erasures is part of `cores/derive.py`.

Run the commands below from this directory. Use Python 3.10 or newer with assertions enabled and a C++20 compiler supporting 128-bit integers. On macOS and Linux the default compiler is c++. Set CXX to select another executable.

## From the planar dictionary to the final count

Use a new directory name for each fresh computation. The maximal-fan calculation includes the exceptional mixed search.

    python3 -m pip install -r requirements.txt
    python3 -B maximal.py run -j 6
    python3 -B cores/derive.py run/final/fans.json core-run
    python3 -B count/count.py core-run/basis.json.gz

The worker count after -j can be changed. The only input to the core calculation is the file of maximal fans. This program produces 4,958 cores, 46,071 generators and 10,704 fan–core incidences. Counting the orbits of their unions gives 53,319,718 types. Neither the earlier classification nor an Atlas database is needed.

## Checking individual proofs

* For the collars in §3 run `python3 -B mixed.py mixed.json`. The output lists the collars, cuts, completions and comparison data.
* For the local list in §4 run `python3 -B maximal.py --words`. It uses only the Python standard library.
* For §§5–6 alone, a copy of the 141 maps from the completed maximal-fan search is included in `example/fans.json`. These commands use only Python's standard library and the compiler.

      python3 -B cores/derive.py example/fans.json example-run
      python3 -B count/count.py example-run/basis.json.gz

See [the maximal-fan notes](maximal.md) for the output files and distributed run. The geometric justifications for [collars and large facets](lib/collars.md) and [the sixty-word search](lib/geometry.md) are kept with the programs. See [the core notes](cores/README.md) for the encoding of walls, generators and symmetry actions. In these technical notes the small fans of §3 are called ordinary at the maximal-fan stage. In §§5–6 ordinary allows every constant facet word.

## Checking the results

The [per-fan table](example/fan-counts.csv) gives the number of cores by kind. The [lists of core identifiers](example/host-cores.json) use the Atlas core numbers and the [fan names](example/names.json) use the search identifiers. See [how to read a run](cores/README.md#reading-a-run) for the distinction between a line of the search output and an Atlas identifier.

The `example` directory includes the [branch counts](example/branches.csv) from the 60-word search, the [log of the core calculation](example/cores.log), and the generator basis. The basis can be counted directly with `python3 -B count/count.py example/basis.json.gz`. To reconstruct it, run the two commands for §§5–6 above. Of these example files only `fans.json` is used to reconstruct the basis. The Atlas host identifiers in the table are supplied for navigation. The core numbers are determined by the calculation.
