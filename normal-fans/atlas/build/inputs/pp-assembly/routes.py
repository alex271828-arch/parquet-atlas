"""All maximal hosts of each finite type, together with wall placements."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
from atlas import Atlas
from algebra import bit_indices, orbit
from deletion import below
from fixed import bevel
from tiles import hosts, rings
import exceptional

HERE = Path(__file__).resolve().parent
PRISM = "dodecagonal prism"
STRIP = "two-cut order 6"


def build():
    a = Atlas()
    routing = [{} for b in a.blocks]
    core = {b["core"]: j for j, b in enumerate(a.blocks) if b["core"]}
    singleton = {}
    for j, b in enumerate(a.blocks):
        if not b["bits"]:
            singleton[a.rows(b["start"])] = j
    with open("records.jsonl") as f, open("routes.jsonl") as g:
        for i, (line, locations) in enumerate(zip(f, g, strict=True), 1):
            if i not in core:
                continue
            j = core[i]
            b = a.blocks[j]
            c, cuts, info, _ = json.loads(line)
            k, n, o = zip(*c)
            cells = list(rings([n[d] for d in o]))
            banks = bevel(c) if b["mode"] == "bevel" else []
            assert len(cuts) + len(banks) == len(b["bits"])
            options = defaultdict(dict)
            seen = set()
            for (h, *enabled), placement in json.loads(locations):
                seen.add(h)
                name = f"G{h:03}"
                on = set(enabled)
                if cuts:
                    flags = [cells[l][0] in on for l in cuts]
                else:
                    flags = [d in on and o[d] in on for d in banks]
                available = sum(1 << d for d, v in enumerate(flags) if v)
                t = below(b, available)
                if t is not None:
                    options[name].setdefault(t, [h] + placement)
            assert seen == {h for h, count in info}
            for name, choices in options.items():
                host = a.hosts[name]
                maximal = [t for t in choices if not any(t != u and t & u == t for u in choices)]
                assert all(set(orbit(t, b["group"])) <= set(maximal) for t in maximal)
                branches = []
                for t in sorted(maximal):
                    old, extra = host.lift(c, choices[t], [cuts[d] for d in bit_indices(t)] if cuts else [],
                                           [banks[d] for d in bit_indices(t)] if banks else [])
                    assert host.contract(old + sum(extra)) == a.assemble(j + 1, t)
                    branches.append([t, old, extra])
                routing[j][name] = branches
            assert any(t == (1 << len(b["bits"])) - 1 for t, _, _ in routing[j][b["host"]])
    special = defaultdict(dict)
    exceptional.enumerate_types(hosts(), placements=special)
    for code, entries in special.items():
        j = singleton[code]
        for name, m in entries.items():
            assert a.hosts[name].contract(m) == code
            routing[j][name] = [[0, m, []]]
    assert all(routing)
    with open("placements.json.gz", "wb") as f:
        f.write(gzip.compress(json.dumps(routing, separators=(",", ":")).encode(), mtime=0))
    print("Validated", sum(len(v) for r in routing for v in r.values()), "placement rules.")
    census(a, routing)


def census(a, routing):
    # Count masks using the generator enumeration's delta stream.
    # A bit per branch indicates that all selected sites so far are available.
    tally = Counter()
    given = Counter()
    for j, (b, r) in enumerate(zip(a.blocks, routing, strict=True), 1):
        full = (1 << len(b["bits"])) - 1
        always = tuple(sorted(h for h, v in r.items() if v[0][0] == full))
        if len(always) == len(r):
            tally[always] += b["types"]
            continue
        tests = [(h, m) for h in r if h not in always for m, _, _ in r[h]]
        all_tests = (1 << len(tests)) - 1
        tables = []
        for chunk in range(3):
            table = [all_tests]
            for i in range(10):
                keep = sum(1 << l for l, (_, m) in enumerate(tests) if m >> (10 * chunk + i) & 1)
                table.extend([v & keep for v in table])
            tables.append(table)
        x, y, z = tables
        partial = Counter()
        for k in range(len(b["chunks"])):
            partial.update(x[m & 1023] & y[(m >> 10) & 1023] & z[m >> 20] for m in a.masks(j, k))
        for testmask, t in partial.items():
            cover = tuple(sorted(set(always) | {tests[i][0] for i in bit_indices(testmask)}))
            tally[cover] += t
    assert sum(tally.values()) == a.size
    unique = Counter()
    dist = Counter()
    for names, t in tally.items():
        maxima = [h for h in names if h != PRISM]
        dist[len(maxima)] += t
        if len(maxima) == 1:
            unique[maxima[0]] += t
        for name in names:
            given[name] += t
    with open("hosts.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(["host", "finite_types", "sole_maximal_host"])
        for h in sorted(given):
            w.writerow([h, given[h], unique[h] if h != PRISM else ""])
    with open("overlaps.csv", "w") as f:
        w = csv.writer(f)
        w.writerow(["finite_types", "hosts"])
        for names, t in sorted(tally.items(), key=lambda x: (-x[1], x[0])):
            w.writerow([t, "|".join(names)])
    print("Top hosts", given.most_common(7))
    print("Counts by number of maximal hosts", sorted(dist.items()))
    print("Distinct host lists", len(tally))


class Routes:
    def __init__(self):
        self.a = Atlas()
        self.data = json.loads(gzip.decompress((HERE / "placements.json.gz").read_bytes()))

    def locate(self, i):
        j, m = self.a.locate(i)
        result = {}
        for h, routes in self.data[j - 1].items():
            for t, old, extra in routes:
                if t & m == m:
                    result[h] = old + sum(w for d, w in zip(bit_indices(t), extra, strict=True) if m >> d & 1)
                    break
        return result

    def under(self, name):
        if name not in self.a.hosts:
            raise ValueError("Unrecognized host")
        for j, (b, r) in enumerate(zip(self.a.blocks, self.data, strict=True), 1):
            if name not in r:
                continue
            caps = [t for t, _, _ in r[name]]
            if caps[0] == (1 << len(b["bits"])) - 1:
                yield from range(b["start"], b["start"] + b["types"])
            else:
                for k in range(len(b["chunks"])):
                    start = b["start"] + self.a.chunk * k
                    for slot, m in enumerate(self.a.masks(j, k)):
                        if any(t & m == m for t in caps):
                            yield start + slot


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    p = parser.add_subparsers(dest="cmd", required=True)
    p.add_parser("build")
    p.add_parser("under").add_argument("host")
    p.add_parser("locate").add_argument("identifier", type=int)
    v = parser.parse_args()
    if v.cmd == "build":
        build()
    elif v.cmd == "under":
        for i in Routes().under(v.host):
            print(i)
    else:
        a = Routes()
        masks = a.locate(v.identifier)
        target = a.a.rows(v.identifier)
        assert all(a.a.hosts[h].contract(m) == target for h, m in masks.items())
        print(json.dumps({h: hex(m) for h, m in masks.items()}))
