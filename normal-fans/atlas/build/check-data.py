"""Regression test for the static site payloads. Python 3.10+, no dependencies.

Run python3 -B build/check-data.py from the atlas directory. Compare the
site to the assembly data in build/inputs and the published proof example.
This checker does not import the site exporter or run a new classification.

A route is checked as ONE labelled sphere. Each edge has either its site
number or a permanent label. An isomorphism preserving those colours proves
that every generator and every union has the intended angular map, even
when individual sites are related by symmetry or cannot occur alone.
"""
from base64 import b64decode
from collections import Counter
import csv
import gzip
from functools import reduce
import json
from math import cos, fsum, hypot, isfinite, pi, sin, sqrt
from operator import or_
from pathlib import Path
import sys
import zlib

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "site/data"
PP = ROOT / "build/inputs/pp-assembly"
sys.path.insert(0, str(PP))
from routes import Routes, PRISM, STRIP
from tiles import rings
from algebra import Host, orbit, act
from deletion import below
from exceptional import verify as verify_planar

if not __debug__:
    raise RuntimeError("Run without -O to enable the checks.")


def read_js(name):
    # Do not evaluate JavaScript.
    content = (DATA / (name + ".js")).read_text().strip()
    prefix = "window.PP" + name.capitalize() + "='"
    assert content.startswith(prefix) and content.endswith("';")
    binary = b64decode(content[len(prefix):-2], validate=True)
    return binary if name == "addresses" else json.loads(zlib.decompress(binary))


def read_csv(name):
    with (PP / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def indices(m):
    return [i for i in range(m.bit_length()) if (m >> i) & 1]


def mask(edges):
    assert edges == sorted(set(edges)) and all(i >= 0 for i in edges)
    return sum(1 << i for i in edges)


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b, strict=True))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def unit(v):
    r = hypot(*v)
    assert r > 1e-10
    return tuple(x/r for x in v)


def shape(rows):
    _, n, o = zip(*rows)
    return [len(list(rings([n[t] for t in o]))), len(n)//2, len(list(rings(n)))]


def test_host(f, h):
    points = f["normals"]
    assert len(points) == len(h.stars)
    assert all(len(v) == 3 and abs(hypot(*v)-1) < 1e-12 for v in points)
    cell = {d: i for i, r in enumerate(rings([h.n[t] for t in h.o])) for d in r}
    assert f["faces"] == [[cell[d] for d in star] for star in h.stars]
    assert len(f["edges"]) == len(h.o)//2
    for d, t in enumerate(h.o):
        u = h.n[d]
        a, b, c = (points[h.node[j]] for j in (d, t, h.o[u]))
        x, y = unit(cross(a, b)), unit(cross(a, c))
        angle = 2*pi/h.k[u]
        assert abs(dot(x,y)-cos(angle)) < 1e-11
        assert abs(dot(a,cross(x,y))-sin(angle)) < 1e-11
        if d < t:
            assert f["edges"][h.id[d]] == [h.node[d], h.node[t], cell[d], cell[t]]
    active = mask(f["active"])
    if f["source"] not in (PRISM, STRIP):
        assert active == (1 << len(f["edges"])) - 1
    assert shape(h.contract(active, False)) == f["stats"]
    return active


def decorated(rows, colors):
    """Canonical labelled darts, with the outgoing edge colour transported on reversal."""
    k, n, o = zip(*rows)
    prev = [None]*len(n)
    for d, e in enumerate(n):
        prev[e] = d
    assert all(colors[d] == colors[e] for d, e in enumerate(o))
    back = [n[o[prev[d]]] for d in range(len(n))]
    best = None
    for step, twin, dye in ((n, o, colors), (prev, back, [colors[i] for i in prev])):
        # Start at a least frequent colour/angle pair to reduce the number of roots.
        keys = list(zip(dye, k))
        count = Counter(keys)
        rare = min(count, key=lambda z: (count[z], z))
        for r, key in enumerate(keys):
            if key != rare:
                continue
            order, ix, word = [r], {r: 0}, []
            for d in order:
                for e in (twin[d], step[d]):
                    if e not in ix:
                        ix[e] = len(order)
                        order.append(e)
                word.append((keys[d], ix[twin[d]], ix[step[d]]))
            assert len(word) == len(rows)
            if best is None or word < best:
                best = word
    return best


def contracted(host, colors):
    """Collapse straight paths, checking that every path has a unique colour."""
    darts = [d for d in range(len(host.k)) if host.id[d] in colors]
    at = [[] for _ in host.stars]
    for d in darts:
        at[host.node[d]].append(d)
    # Sort rays in increasing angular order rather than relying on a numbering
    # convention in Host.contract or the exporter.
    turn, gap = {}, {}
    for rays in at:
        rays.sort(key=host.angle.get)
        for a, b in zip(rays, rays[1:]+rays[:1]):
            turn[a] = b
            gap[b] = (host.angle[b] - host.angle[a]) % 720
            if len(rays) == 2:
                assert gap[b] == 360
            else:
                assert 0 < gap[b] < 360 and 720 % gap[b] == 0
    roots = [d for d in darts if gap[d] != 360]
    ix = {d: i for i, d in enumerate(roots)}
    rows, labels, covered = [], [], set()
    for d in roots:
        label = colors[host.id[d]]
        t = d
        while True:
            assert t not in covered and colors[host.id[t]] == label
            covered.add(t)
            t = host.o[t]
            if t in ix:
                break
            t = turn[t]
        rows.append((720//gap[d], ix[turn[d]], ix[t]))
        labels.append(label)
    assert covered == set(darts)
    return decorated(rows, labels)


def colored_support(base, packets):
    colors = {e: -1 for e in base}
    for site, edges in packets.items():
        assert edges and colors.keys().isdisjoint(edges)
        colors.update(dict.fromkeys(edges, site))
    return colors


def metric_check(f, h, pos, code, cert):
    """Match the exact dissection witness up to an isometry and measure tangent closure."""
    weights = pos["weights"]
    assert all(isfinite(w) and w > 0 for w in weights)
    assert verify_planar(code, cert)
    # The rounded values identify exact coefficients in Q(sqrt(5)).
    labels = [tuple(p) for p in cert]
    lookup = {a+b*sqrt(5): (a,b) for a,b in labels}
    assert len(lookup) == len(set(labels))
    tagged = {}
    balances = [[] for _ in f["normals"]]
    for e, w in zip(pos["base"], weights, strict=True):
        tagged[e] = lookup[w]
        a, b = f["edges"][e][:2]
        for i, j in ((a,b), (b,a)):
            p, q = f["normals"][i], f["normals"][j]
            c = dot(p,q)
            t = unit(tuple(y-c*x for x,y in zip(p,q)))
            balances[i].append(tuple(w*x for x in t))
    # Straight two-valent nodes are checked too.
    residual = max(hypot(*(fsum(axis) for axis in zip(*row))) for row in balances)
    assert residual < 1e-10 * max(weights)
    dye = [None]*len(code)
    values = iter(labels)
    for d, (_, _, t) in enumerate(code):
        if d < t:
            dye[d] = dye[t] = next(values)
    assert next(values, None) is None
    assert contracted(h, tagged) == decorated(code, dye)
    return residual/max(weights)


def unpack(chunk):
    """Read the independently delta-coded address list of a single page."""
    result = []
    prev = value = shift = 0
    for b in zlib.decompress(chunk):
        value |= (b & 127) << shift
        if b < 128:
            assert value > 0 or not result
            prev += value
            result.append(prev)
            value = shift = 0
        else:
            shift += 7
            assert shift <= 28
    assert shift == 0 and result
    return result


def cap_tables(caps):
    """Which placement bounds contain each possible low or high half-mask?"""
    width = max(caps).bit_length()
    half = (width+1)//2
    def table(start, end):
        t = [(1 << len(caps))-1]
        for bit in range(start, end):
            bits = sum(1 << j for j, m in enumerate(caps) if (m >> bit) & 1)
            t.extend([a & bits for a in t])
        return t
    return table(0, half), table(half, width), (1 << half)-1, half


def test_addresses(book, blob, step, offset, block, ref, scopes, overlaps):
    """Compare the whole packed index and reconstruct the host membership census."""
    j, n = block["id"], block["types"]
    full = (1 << len(ref["bits"]))-1
    caps = sorted({m for row in scopes.values() for m in row})
    assert caps[-1] == full
    if len(caps) > 1:
        lo, hi, low_bits, shift = cap_tables(caps)
    count = Counter()
    pending = {min(orbit(g, ref["group"])) for g in block["gen"] + caps}
    previous = -1
    nt = 0
    if n == 1:
        assert block["chunks"] == [] and full == 0 and pending == {0}
        pending.clear()
        nt = 1
    for k, (start, size, last) in enumerate(block["chunks"]):
        assert [start,size] == ref["chunks"][k] and start == offset
        offset += size
        masks = unpack(blob[start:offset])
        assert len(masks) == min(step,n-nt) and previous < masks[0]
        assert masks[-1] == last and masks == book.masks(j,k)
        previous = last
        nt += len(masks)
        if pending:
            pending.difference_update(masks)
        if len(caps) > 1:
            count.update(lo[m & low_bits] & hi[m >> shift] for m in masks)
    assert nt == n and (n == 1 or previous == full)
    assert not pending
    if len(caps) == 1:
        count[1] = nt
    host_flags = {h: sum(1 << caps.index(m) for m in ms) for h, ms in scopes.items()}
    totals = Counter()
    for flags, size in count.items():
        members = tuple(sorted(h for h, host in host_flags.items() if host & flags))
        assert members
        overlaps[members] += size
        for h in members:
            totals[h] += size
    return offset, totals


def check_slices(b, ref, a, locations, observed):
    """Reconstruct old maps, feasibility and host membership from each setting."""
    n = b["new"]
    if not n:
        j, = b["legacy"]
        assert ref["bits"] == a.blocks[j-1]["bits"]
        assert ref["constant"] == a.blocks[j-1]["constant"]
        assert ref["host"] == a.blocks[j-1]["host"]
        assert {h:set(caps) for h,caps in locations[j].items()} == observed
        return
    sys.path.insert(0,str(PP.parent/"pp-shift"))
    from confirm import slice_on_sites
    h = a.hosts[ref["host"]]
    assert sorted({j for j,p in b["slices"].values()}) == sorted(b["legacy"])
    for setting in range(1<<n):
        gs = sorted(slice_on_sites(b["gen"],setting,n))
        if not gs:
            assert str(setting) not in b["slices"]
            continue
        j, perm = b["slices"][str(setting)]
        old = a.blocks[j-1]
        assert sorted(perm) == list(range(n,len(ref["bits"])))
        assert gs == sorted(act(g,perm)>>n for g in old["gen"])
        assert {tuple(perm.index(g[t]) for t in perm)
                for g in b["group"] if act(setting,g)==setting} == set(map(tuple,old["group"]))
        # Contract with all the old sites identified individually. Agreement
        # in this one coloured map verifies the addresses of all subsets.
        base = ref["constant"] | sum(ref["bits"][i] for i in indices(setting))
        new_map = colored_support(indices(base),{i:indices(ref["bits"][t]) for i,t in enumerate(perm)})
        old_map = colored_support(indices(old["constant"]),{i:indices(m) for i,m in enumerate(old["bits"])})
        assert contracted(h,new_map) == contracted(a.hosts[old["host"]],old_map), (b["core"],setting)
        # Independently restrict each new cap to this slice, discard dominated
        # subcaps and compare to the original fan-by-fan maximal placements.
        found = {}
        for name,caps in observed.items():
            candidates = {below(old,sum(1<<i for i,t in enumerate(perm) if (cap>>t)&1))
                          for cap in caps if cap & setting == setting}
            candidates.discard(None)
            if candidates:
                found[name] = {x for x in candidates if not any(x!=y and x&y==x for y in candidates)}
        assert found == {h:set(caps) for h,caps in locations[j].items()}, (b["core"],setting)


def check_proof(data, basis, assembly, xwalk):
    """Compare the archive to the independently numbered maps in the proof."""
    example = ROOT.parent / "proofs/example"
    names = json.loads((example / "names.json").read_text())
    fans = json.loads((example / "fans.json").read_text())
    incidence = json.loads((example / "host-cores.json").read_text())
    with gzip.open(example / "basis.json.gz") as f:
        proof = json.load(f)
    # The last two hosts have different subdivisions and wall indices.
    # Their affected cores have no sites. Compare their canonical maps below.
    sources = {"G140": PRISM, "G141": STRIP}
    hosts = {k: Host(fans[v]) for k,v in names.items()}
    assert set(names) == set(incidence)
    assert {sources.get(k,k) for k in names} == set(assembly.hosts)
    for k,h in hosts.items():
        if k not in sources:
            a = assembly.hosts[k]
            assert (h.k,h.n,h.o) == (a.k,a.n,a.o)
    for i,(row,ref) in enumerate(zip(proof,basis,strict=True),1):
        assert i == row["core"]
        key = row["host"]
        assert sources.get(key,key) == ref["host"]
        for field in ("bits","kinds","gen","group"):
            assert row[field] == ref[field], (i,field)
        if key in sources:
            assert not row["bits"]
            assert hosts[key].contract(row["constant"]) == assembly.hosts[ref["host"]].contract(ref["constant"])
        else:
            assert row["constant"] == ref["constant"]
    with (example / "fan-counts.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    assert sorted(r["Search"] for r in rows) == sorted(names)
    assert sorted(r["Atlas"] for r in rows) == sorted(xwalk)
    for line in rows:
        k = line["Search"]
        h = xwalk[line["Atlas"]]
        assert sources.get(k,k) == h and names[k] == line["Key"]
        expected = sorted(i for group in incidence[k].values() for i in group)
        assert sorted(r["id"] for r in data["routes"][h]) == expected
        assert len(expected) == int(line["Total cores"])
    print("The proof example agrees on every core, generator, symmetry group and fan–core incidence.", flush=True)


def main():
    hosts, data, blob = (read_js(i) for i in ("hosts", "catalogue", "addresses"))
    routes = Routes()
    a = routes.a
    assert blob == a.index and data["step"] == a.chunk
    basis = json.load(gzip.open(PP.parent/"pp-shift/basis-extended.json.gz"))
    xwalk = {r["project"]: r["generated"] for r in read_csv("crosswalk")}
    xwalk.update(M140=PRISM, M141=STRIP)
    assert set(hosts) == set(xwalk) and len(hosts) == 141
    assert set(data["routes"]) == set(data["tops"]) == set(a.hosts)
    check_proof(data, basis, a, xwalk)
    by_name, active = {}, {}
    rows = [dict() for _ in basis]
    for name, f in hosts.items():
        h = xwalk[name]
        assert f["code"] == name and f["source"] == h
        by_name[h] = f
        active[h] = test_host(f, a.hosts[h])
        for row in data["routes"][h]:
            j = row["id"]
            assert 1 <= j <= len(rows) and h not in rows[j-1]
            rows[j-1][h] = row
    lengths = json.loads((PP / "lengths.json").read_text())
    assert len(lengths) == 155 and data["blocks"][0] is data["legacy"][0] is None
    first_special = len(a.blocks) + 1 - len(lengths)
    assert len(data["blocks"])-1 == len(basis) == 4958
    assert len(data["legacy"])-1 == len(a.blocks) == 7696
    assert sorted(j for b in data["blocks"][1:] for j in b["legacy"]) == list(range(1,7697))
    offset = total = positions = generators = special = 0
    max_error = 0.0
    tops, overlaps, host_totals = {}, Counter(), Counter()
    locations, totals = {}, {}
    for j,(block,ref,raw) in enumerate(zip(data["legacy"][1:],a.blocks,routes.data,strict=True),1):
        assert j == block["id"] and block["start"] == total+1
        assert block["gen"] == sorted(ref["gen"])
        for field in ("types","start","group"):
            assert ref[field] == block[field]
        locations[j] = {h:tuple(p[0] for p in entries) for h,entries in raw.items()}
        offset, totals[j] = test_addresses(a,blob,data["step"],offset,block,ref,locations[j],overlaps)
        total += block["types"]
        host_totals.update(totals[j])
        if j%2000 == 0:
            print(f"{total:,} addresses checked", flush=True)
    assert total == a.size == 53_319_718 and offset == len(blob)
    assert host_totals == {r["host"]:int(r["finite_types"]) for r in read_csv("hosts")}
    assert overlaps == {tuple(r["hosts"].split("|")):int(r["finite_types"]) for r in read_csv("overlaps")}
    for i, (block, ref, row) in enumerate(zip(data["blocks"][1:],basis,rows,strict=True),1):
        assert i == block["id"] == block["core"]
        for field in ("group","kinds","new","original"):
            assert ref[field] == block[field], (i,field)
        assert block["gen"] == sorted(ref["gen"])
        for j,c in zip(block["legacy"],block["original"],strict=True):
            assert c == (a.blocks[j-1]["core"] or 9979 + j-first_special)
        assert block["types"] == ref["count"] == sum(a.blocks[j-1]["types"] for j in block["legacy"])
        assert set(row) == set.union(*(set(locations[j]) for j in block["legacy"]))
        observed = {h:{p["cap"] for p in entry["pos"]} for h,entry in row.items()}
        check_slices(block,ref,a,locations,observed)
        base_host = a.hosts[ref["host"]]
        code = base_host.contract(ref["constant"])
        assert shape(code) == block["stats"]
        reference_codes = {}
        for name, entry in row.items():
            assert sum(totals[j][name] for j in block["legacy"]) == entry["n"] > 0, (i,name)
            h = a.hosts[name]
            for branch,p in enumerate(entry["pos"]):
                positions += 1
                cap = p["cap"]
                assert set(orbit(cap,block["group"])) <= observed[name]
                packets = {int(t): es for t,es in p["extra"].items()}
                assert sorted(packets) == indices(cap)
                eligible = [g for g in block["gen"] if g & cap == g]
                assert reduce(or_, eligible) == cap
                generators += len(eligible)
                labels = colored_support(p["base"], packets)
                rich = mask(sorted(labels))
                assert (rich & active[name]) == rich
                if rich == active[name]:
                    j = block["legacy"][0]
                    old_mask = cap
                    if block["new"]:
                        j,perm = block["slices"][str(cap & ((1<<block["new"])-1))]
                        old_mask = sum(1<<k for k,t in enumerate(perm) if cap>>t&1)
                    top = a.identify(j,old_mask)
                    assert tops.setdefault(name,[i,branch,top])[2] == top
                if cap not in reference_codes:
                    ref_packets = {t: indices(ref["bits"][t]) for t in indices(cap)}
                    colors = colored_support(indices(ref["constant"]),ref_packets)
                    reference_codes[cap] = contracted(base_host,colors)
                assert contracted(h,labels) == reference_codes[cap], (i,name,branch)
                if block["legacy"][0] >= first_special:
                    cert = lengths[block["legacy"][0] - first_special]
                    err = metric_check(by_name[name], h, p, code, cert)
                    max_error = max(err,max_error)
                    special += 1
                else:
                    assert "weights" not in p
        if i % 1000 == 0:
            print(f"{i:,} cores checked", flush=True)
    assert tops == data["tops"]
    assert sum(len(row) for row in rows)==10704 and positions==11141
    assert sum(sum(bool(g) for g in b["gen"]) for b in basis)==41544
    print(f"Verified {len(hosts)} fans, {len(rows):,} cores, {positions:,} placements, "
          f"{generators:,} generator choices including empty and {total:,} assembly addresses.")
    print(f"All {len(overlaps)} distinct host sets and all per-host totals match. "
          f"{special} certified placements, worst relative residual {max_error:.2g}.")


if __name__ == "__main__":
    main()
