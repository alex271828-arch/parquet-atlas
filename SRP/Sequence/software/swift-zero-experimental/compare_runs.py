"""Compare exact proper classes of fold development, face walks and saved Swift metrics."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from solve_zero import ctx, runtime
from classifier_dispatch import _body
from compare_one import (Metrics, ledger, orientation_test, read, reference_keys,
                         require, validate_orbits)


class Tables(Metrics):
    """Use archived, digest-bound squared distances for Swift's labeled bank.

    Recompute every new table from its coordinates. The handedness test uses
    the first noncoplanar tetrahedron in each minimizing labelling.
    """
    def __init__(self, faces):
        super().__init__(faces)
        self.cache = ({},{})
        self.pairs = list(combinations(self.labels,2))
        slot = {e:i for i,e in enumerate(self.pairs)}
        self.orderings = [(p, [slot[tuple(sorted((p[i],p[j])))] for i,j in self.pairs])
                          for p in self.actions]

    def key(self, row, *, new):
        require(row["vertex_order"] == self.labels, "wrong vertex order")
        points = {v:tuple(map(runtime.parse,p)) for v,p in enumerate(row["coordinates_exact"])}
        require(len(points) == len(self.labels), "wrong number of vertices")
        if new:
            raw = _body(points, {}, self.cache)["squared_distances_exact"]
        else:
            raw = row["squared_distances_exact"]
        require(len(raw) == len(self.pairs), "incomplete metric")
        require(all(d == self.expected[e].text() for e,d in zip(self.pairs,raw)
                    if e in self.expected), "incorrect face chord")
        best = min(tuple(raw[i] for i in order) for p,order in self.orderings)
        sign = orientation_test(points)
        a,b,c = self.faces[0][:3]
        hands = set()
        for p,order in self.orderings:
            if any(raw[i] != d for i,d in zip(order,best)):
                continue
            for v in self.labels:
                if v not in (a,b,c):
                    s = sign(p[a],p[b],p[c],p[v])
                    if s:
                        hands.add(s)
                        break
            else:
                raise ValueError("planar realization")
        if new:
            require(row["chiral"] is (len(hands) == 1), "incorrect chirality")
        return best, sum(hands)

    def orbits(self, result):
        rows = result["realizations"]
        require(result["k"] == 0 and result["global_search_complete"]
                and result["unit_edge_length"] == 1, "wrong scope")
        require(len(rows) == result["proper_count"] and
                result["status"] == ("COMPLETE" if rows else "EMPTY"), "wrong decision")
        counts = [p["interior_vertices"] for p in rows]
        require(sorted(counts) == counts and len({p["id"] for p in rows}) == len(rows),
                "incorrect ordering or duplicate ID")
        keys = [self.key(p,new=True) for p in rows]
        validate_orbits(keys)
        return dict(zip(keys,counts))


def check(root, case, swift):
    walk, folds = [read(folder/"results"/(case+".json")) for folder in (root,root/"folds")]
    require(walk["route"] == "face_walk" and folds["route"] == "folds", "unexpected route")
    require(all(walk[k] == folds[k] for k in ("case","candidate_id","faces","input_labels")),
            "different input maps")
    tables = Tables(walk["faces"])
    keys = tables.orbits(walk)
    require(tables.orbits(folds) == keys, "different proper classes or interior counts")
    info = dict(case=case,status="MATCH",proper_count=len(keys))
    if swift is not None:
        n = int(case.split("FDE")[0])
        folder = swift/f"pass-{n:02}"
        old = ledger(folder,n)[case]
        require(old["candidate_id"] == walk["candidate_id"]
                and old["status"].upper() == walk["status"], "Swift decision mismatch")
        source = read(folder/old["input"],old["input_sha256"])
        require(runtime.normalize(source["faces"])[1] == walk["faces"], "Swift face mismatch")
        require(reference_keys(folder,old,tables) == set(keys), "Swift proper classes differ")
        info["reference"] = "Swift 2.0"
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("passes",type=int,nargs="+")
    parser.add_argument("--swift",type=Path,help="also compare to a complete Swift reference")
    args = parser.parse_args()
    reports = []
    with ctx.workprec(192):
        for n in args.passes:
            index = read(args.run/f"pass-{n:02}.json")
            for item in index["decisions"]:
                reports.append(check(args.run,item["case"],args.swift))
    print(json.dumps(dict(counts=dict(Counter(r["status"] for r in reports)),
                          comparisons=reports),indent=2))


if __name__ == "__main__":
    main()
