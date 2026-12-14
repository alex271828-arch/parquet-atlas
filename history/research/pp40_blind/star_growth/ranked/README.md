# Independent control and disk-order comparison

The graph-first control reads all three-connected plane graphs of a given order with face degrees at most five, generated directly by stock plantri. It traces each face from the rotation system and tries every marked angle word of the correct degree. At each vertex it checks positive angle deficit and the strict side inequality for the spherical link. Final isomorphism keys and the optional geometric filter use the same encoding and test as the engine being audited. No list of realized polyhedra enters the control.

The alternative disk engine preserves the shellable-parent proof of the base enumerator. For every permissible inverse face deletion, it computes the loss in edges whose endpoints both have complete stars. Ties favor fewer lost complete stars, fewer lost pairs of corners sharing a vertex, and finally the original rooted dart order. It accepts the first parent in this order admitting a shelling back to the distinguished root. All acceptance tests inspect the child alone and its candidate face deletion. The original construction provides one shelling witness, so the new order defines an acyclic unique rooted parent. This variant changes which partial maps lead to each final map. Near the root it also differentiates parents before the first star is complete by the corner-pair score.

From the workspace root, run these commands in a fresh output directory with plantri 5.5 on PATH. Each invocation uses one process.

```sh
src=research/pp40_blind/star_growth/ranked
work=$(mktemp -d)
c++ -O3 -std=c++17 -DPP_SHARED_HINGES research/pp57_blind/growth/growth.cpp -lsqlite3 -o "$work/stock"
c++ -O3 -std=c++17 "$src/growth.cpp" -lsqlite3 -o "$work/ranked"
c++ -O3 -std=c++17 "$src/map_oracle.cpp" -lsqlite3 -o "$work/map-oracle"
c++ -O3 -std=c++17 "$src/star_audit.cpp" -lsqlite3 -o "$work/star-audit"
mkdir "$work/oracle"
python3 "$src/run_controls.py" "$work/stock" "$work/ranked" "$work/controls" --only small
python3 "$src/run_controls.py" "$work/stock" "$work/ranked" "$work/pilot" --only forty
for n in 4 5 6 7
do
  plantri -apf5 "$n" | "$work/map-oracle" "$work/oracle/v$n.tsv" > "$work/oracle/v$n.json"
  for h in 0 1
  do
    "$work/star-audit" "$n" "$h" "$work/controls/forced-v$n-h$h"
  done
done
python3 "$src/report.py" "$work"
```

The V40 pilots compare equal node allowances. Changing the parent changes the subtrees, so their wall times concern the two timed prefixes only. The green check on small cases is equality of the entire set of canonical marked map keys against the graph-first oracle. The checker also records when a closed map was reached by filling more than one complementary disk.
