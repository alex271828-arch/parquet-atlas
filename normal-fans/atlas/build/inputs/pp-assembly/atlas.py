"""Access, decompose and combine finite PP types. Uses the standard library."""

import argparse
from bisect import bisect_right
from functools import lru_cache
import gzip
import json
from pathlib import Path
import sys
import zlib

from algebra import Host, bit_indices, support, orbit, joins
from series import standard
from tiles import hosts

HERE = Path(__file__).resolve().parent


def decode(buf):
    s = 0
    v = 0
    for a in buf:
        v += (a & 127) << s
        if a < 128:
            yield v
            s = 0
        else:
            s += 7
    assert s == 0


def decompose(r, m):
    """One irredundant union. There can be several such expressions."""
    if not m:
        if 0 not in r["gen"]:
            raise ValueError("No empty choice on this core")
        return [0]
    left = m
    candidates = [g for g in r["gen"] if g & m == g]
    used = []
    while left:
        g = max(candidates, key=lambda q: (q & left).bit_count())
        if not left & g:
            raise ValueError("Not generated in this block")
        used.append(g)
        left &= ~g
    for g in list(used):
        t = 0
        for h in used:
            if h != g:
                t |= h
        if t == m:
            used.remove(g)
    return used


class Atlas:
    def __init__(self):
        data = json.loads(gzip.decompress((HERE / "catalogue.json.gz").read_bytes()))
        self.blocks = data["blocks"]
        self.chunk = data["step"]
        self.starts = [r["start"] for r in self.blocks]
        self.size = self.starts[-1] + self.blocks[-1]["types"] - 1
        self.index = (HERE / "index.pack").read_bytes()
        self.hosts = {
            name: Host(c) for name, c in (hosts() | data["supplement"]).items()
        }

    def block(self, j):
        if not 1 <= j <= len(self.blocks):
            raise IndexError("Unknown block")
        return self.blocks[j - 1]

    @lru_cache(8)
    def masks(self, j, k):
        r = self.block(j)
        if r["types"] == 1:
            assert k == 0
            return [0]
        offset, size = r["chunks"][k]
        out = list(decode(zlib.decompress(self.index[offset : offset + size])))
        assert len(out) == min(self.chunk, r["types"] - k * self.chunk)
        return out

    def locate(self, i):
        if not 1 <= i <= self.size:
            raise IndexError("Finite identifier outside index")
        j = bisect_right(self.starts, i)
        k, slot = divmod(i - self.starts[j - 1], self.chunk)
        return j, self.masks(j, k)[slot]

    def identify(self, j, m):
        r = self.block(j)
        support(r, m)
        v = min(orbit(m, r["group"]))
        lo = 0
        hi = (r["types"] + self.chunk - 1) // self.chunk
        while lo < hi:
            k = (lo + hi) // 2
            if self.masks(j, k)[-1] < v:
                lo = k + 1
            else:
                hi = k
        return r["start"] + lo * self.chunk + self.masks(j, lo).index(v)

    def assemble(self, j, m, canonical=True):
        r = self.block(j)
        return self.hosts[r["host"]].contract(support(r, m), canonical)

    def rows(self, i, canonical=True):
        return self.assemble(*self.locate(i), canonical=canonical)

    def explain(self, i):
        j, m = self.locate(i)
        r = self.block(j)
        gens = decompose(r, m)
        return dict(
            identifier=i,
            block=j,
            mode=r["mode"],
            host=r["host"],
            types_in_block=r["types"],
            selection=m,
            active_sites=list(bit_indices(m)),
            wall_mask=hex(support(r, m)),
            aligned_generators=gens,
            generator_types=[self.identify(j, v) for v in gens],
        )

    def products(self, i, k):
        j, x = self.locate(i)
        other, y = self.locate(k)
        if j != other:
            raise ValueError("Select two PP types with the same core")
        return [self.identify(j, m) for m in joins(self.block(j), x, y)]

    def enumerate(self):
        """Yield every finite type once as (identifier, block, mask)."""
        for j, r in enumerate(self.blocks, 1):
            for k in range((r["types"] + self.chunk - 1) // self.chunk):
                start = r["start"] + k * self.chunk
                for i, m in enumerate(self.masks(j, k), start):
                    yield i, j, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    p = parser.add_subparsers(dest="cmd", required=True)
    for name, params, desc in [
        ("show", ["id"], "explain an indexed type and show its canonical darts"),
        ("explain", ["id"], "give a decomposition and the maximal host"),
        ("block", ["j"], "list generators and permutations on one block"),
        ("series", ["n"], "four standard families at order n >= 3"),
        ("product", ["a", "b"], "all relative alignments of two types in one block"),
        ("make", ["j", "mask"], "assemble a feasible site mask on block j"),
        ("collect", ["j", "mask"], "identify a feasible site mask on block j"),
        ("stream", [], "stream every (id, block, mask) triple as CSV"),
    ]:
        sub = p.add_parser(name, help=desc)
        for a in params:
            sub.add_argument(a, type=lambda s: int(s, 0))
    a = parser.parse_args()
    if a.cmd == "series":
        result = dict(standard(a.n))
    else:
        book = Atlas()
        if a.cmd == "stream":
            for i, j, m in book.enumerate():
                print(i, j, m, sep=",")
            return
        if a.cmd == "show":
            result = book.explain(a.id) | dict(darts=book.rows(a.id))
        elif a.cmd == "explain":
            result = book.explain(a.id)
        elif a.cmd == "make":
            result = book.assemble(a.j, a.mask)
        elif a.cmd == "collect":
            result = book.identify(a.j, a.mask)
        elif a.cmd == "product":
            result = book.products(a.a, a.b)
        else:
            result = {k: v for k, v in book.block(a.j).items() if k != "chunks"}
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    try:
        main()
    except (ValueError, IndexError) as error:
        sys.exit(str(error))
